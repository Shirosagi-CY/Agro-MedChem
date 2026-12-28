"""Single-turn host CLI transport. No vault access, model routing or local tools.

The caller supplies a per-project text context. Only the returned final message
can be used for decisions. on_text is a transient preview, never a command.
"""
import json
import os
from pathlib import Path
import queue
import re
import signal
import subprocess
import tempfile
import threading
import time


class HostError(RuntimeError):
    """Safe to show in the workbench. Never include raw CLI logs or events."""


class Cancelled(HostError):
    pass


_TIMEOUT = 180
_MAX_LINE = 4 * 1024 * 1024
_MAX_TEXT = 512 * 1024
_INSTRUCTIONS = (
    "You are a text-only research assistant for a single project. "
    "Only use the supplied context. Do not access tools, files or other sessions. "
    "Reply once in the requested format. A proposed action is text, never execute it."
)
_PROTOCOL = "Agent 通信不完整或版本不兼容。请检查本机 Agent。"
_ISOLATION = "未能确认独立的纯文本会话，已停止。请检查 Agent 的全局指令、工具和版本。"
_FAILED = "Agent 未能完成回复。请在原 Agent 中核对登录、默认模型、网络及额度。"


def name():
    value = os.environ.get("AGRO_AGENT", "codex").strip().lower()
    if value not in ("codex", "claude"):
        raise HostError("启动环境 AGRO_AGENT 仅支持 codex 或 claude。")
    return value


def _desktop_codex():
    # A desktop installation may be absent from the PATH of a double-clicked app.
    import winreg
    packages = (r"Software\Classes\Local Settings\Software\Microsoft\Windows"
                r"\CurrentVersion\AppModel\Repository\Packages")
    try:
        with winreg.OpenKey(winreg.HKEY_CURRENT_USER, packages) as key:
            for i in range(winreg.QueryInfoKey(key)[0]):
                pkg = winreg.EnumKey(key, i)
                if pkg.startswith("OpenAI.Codex_") and pkg.endswith("__2p2nqsd0c76g0"):
                    with winreg.OpenKey(key, pkg) as sub:
                        root = Path(winreg.QueryValueEx(sub, "PackageRootFolder")[0])
                        yield root / "app" / "resources" / "codex.exe"
    except OSError:
        pass


def _candidates(agent):
    if os.name == "nt" and agent == "codex":
        yield from _desktop_codex()
    for part in os.get_exec_path():
        folder = Path(part.strip('"'))
        if not folder.is_absolute():
            continue
        if os.name != "nt":
            yield folder / agent
            continue
        # Never run a .cmd or PowerShell shim through a shell.
        yield folder / (agent + ".exe")
        modules = folder / "node_modules"
        if agent == "claude":
            yield modules / "@anthropic-ai" / "claude-code" / "bin" / "claude.exe"
        else:
            npm = modules / "@openai" / "codex" / "node_modules" / "@openai"
            arch = "arm64" if os.environ.get("PROCESSOR_ARCHITECTURE") == "ARM64" else "x64"
            yield from (npm / ("codex-win32-" + arch)).glob("vendor/*/bin/codex.exe")


def _command(agent):
    for path in _candidates(agent):
        if path.is_absolute() and path.is_file() and os.access(str(path), os.X_OK):
            return [str(path)]
    raise HostError("未找到本机 %s CLI，请先在原 Agent 中完成安装和登录。" % agent)


def _options(cwd):
    # Keep the CLI's own login and model environment. Drop inherited session
    # handles, parent tool pipes, workspace hints and diagnostic overrides.
    skip = ("AGRO_", "CODEX_MCP_", "CODEX_APP_", "CODEX_THREAD_", "CODEX_SESSION_",
            "CODEX_TASK_", "CODEX_INTERNAL_", "GIT_", "CLAUDE_CODE_SESSION_")
    blocked = {"CODEX_TOOL_CALL_ID", "CODEX_PERMISSION_PROFILE", "CODEX_SQLITE_HOME",
               "CLAUDECODE", "CLAUDE_CODE_ENTRYPOINT", "CLAUDE_CODE_DEBUG",
               "PYTHONPATH", "NODE_OPTIONS", "RUST_LOG", "PWD", "OLDPWD"}
    env = {k: v for k, v in os.environ.items()
           if not k.upper().startswith(skip) and k.upper() not in blocked}
    env.update(CLAUDE_CODE_DISABLE_AUTO_MEMORY="1", CLAUDE_CODE_DISABLE_NONESSENTIAL_TRAFFIC="1")
    return dict(cwd=cwd, env=env, shell=False, stderr=subprocess.DEVNULL,
                creationflags=subprocess.CREATE_NO_WINDOW if os.name == "nt" else 0,
                start_new_session=os.name != "nt")


def _local(cmd, options):
    try:
        p = subprocess.run(cmd, stdin=subprocess.DEVNULL, stdout=subprocess.PIPE,
                           timeout=10, **options)
    except (OSError, subprocess.TimeoutExpired):
        raise HostError("本机 Agent 无法启动或检测超时。") from None
    if p.returncode or len(p.stdout) > _MAX_LINE:
        raise HostError("Agent 配置或版本与受限模式不兼容。请在原 Agent 中检查。")
    return p.stdout


def _version(cmd, options, agent):
    capture = re.search(rb"\b(\d+)\.(\d+)\.(\d+)(?:-[a-zA-Z0-9.-]+)?", _local(cmd + ["--version"], options))
    minimum = (0, 180, 0) if agent == "codex" else (2, 1, 210)
    if not capture or tuple(map(int, capture.groups())) < minimum:
        raise HostError("%s 需要支持隔离会话的版本，当前验证起点为 %s。" %
                        (agent, ".".join(map(str, minimum))))
    return capture.group().decode("ascii")


def probe():
    """Local executable/version check only. Do not start a chat or read credentials."""
    agent, version = "", ""
    try:
        agent = name()
        with tempfile.TemporaryDirectory(prefix="agro-check-") as d:
            version = _version(_command(agent), _options(d), agent)
    except (HostError, OSError) as e:
        message = str(e) if isinstance(e, HostError) else "无法建立临时工作目录。"
        return dict(name=agent, available=False, version=version, message=message)
    return dict(name=agent, available=True, version=version,
                message="已找到 %s，登录与模型可用性在发送时验证。" % agent)


def _check(cancelled, deadline):
    if cancelled and cancelled():
        raise Cancelled("已取消本次对话。")
    if time.monotonic() >= deadline:
        raise HostError("Agent 回复超时，本次请求已停止。")


class _Pipe:
    """Bounded JSONL stream. Both reads and large stdin writes must be interruptible."""
    def __init__(self, cmd, options, cancelled, deadline):
        self.cancelled, self.deadline = cancelled, deadline
        self.lines = queue.Queue(maxsize=256)
        self.done = threading.Event()
        self.proc = subprocess.Popen(cmd, stdin=subprocess.PIPE, stdout=subprocess.PIPE, **options)
        threading.Thread(target=self._reader, daemon=True).start()

    def _reader(self):
        while not self.done.is_set():
            try:
                line = self.proc.stdout.readline(_MAX_LINE + 1)
            except (OSError, ValueError):
                line = b""
            while not self.done.is_set():
                try:
                    self.lines.put(line, timeout=.1)
                    break
                except queue.Full:
                    continue
            if not line or len(line) > _MAX_LINE:
                break

    def send(self, message, last=False):
        payload = message if isinstance(message, str) else json.dumps(message, ensure_ascii=False)
        finished = threading.Event()
        success = []

        def write():
            try:
                self.proc.stdin.write((payload + "\n").encode("utf8"))
                self.proc.stdin.flush()
                if last:
                    self.proc.stdin.close()
                success.append(True)
            except (OSError, ValueError):
                pass
            finally:
                finished.set()

        _check(self.cancelled, self.deadline)
        threading.Thread(target=write, daemon=True).start()
        while not finished.wait(.1):
            _check(self.cancelled, self.deadline)
        if not success:
            raise HostError(_PROTOCOL)

    def receive(self):
        while True:
            _check(self.cancelled, self.deadline)
            try:
                line = self.lines.get(timeout=.1)
            except queue.Empty:
                continue
            if len(line) > _MAX_LINE or not line.endswith(b"\n"):
                raise HostError(_PROTOCOL)
            event = json.loads(line.decode("utf8"))
            if not isinstance(event, dict):
                raise HostError(_PROTOCOL)
            return event

    def close(self):
        self.done.set()
        if self.proc.poll() is None:
            try:
                if os.name == "nt":
                    self.proc.kill()
                else:
                    os.killpg(self.proc.pid, signal.SIGKILL)
            except ProcessLookupError:
                pass
        self.proc.wait(timeout=5)
        try:
            self.proc.stdin.close()
        except BrokenPipeError:
            pass
        self.proc.stdout.close()


def _codex_args(cmd, options):
    # isolatedDynamicTools below is the security boundary. These settings also
    # disable auxiliary processes and direct transient state to the fresh cwd.
    off = ("hooks shell_tool shell_snapshot unified_exec apps plugins memories "
           "browser_use computer_use multi_agent goals image_generation "
           "code_mode_host remote_control chronicle external_agent_memory_import")
    config = ["features.%s=false" % key for key in off.split()]
    config += ["project_doc_max_bytes=0", "notify=[]", 'web_search="disabled"',
               'history.persistence="none"', "include_environment_context=false",
               "analytics.enabled=false", "otel.log_user_prompt=false",
               "sqlite_home=" + json.dumps(options["cwd"], ensure_ascii=False)]
    args = [x for item in config for x in ("-c", item)]
    return cmd + ["app-server", "--stdio", "--strict-config", "--log-dir", options["cwd"]] + args


def _codex(pipe, cwd, prompt, emit):
    def rpc(index, method, params):
        pipe.send(dict(id=index, method=method, params=params))
        while True:
            obj = pipe.receive()
            if "id" in obj:
                if "method" in obj or obj["id"] != index:
                    raise HostError(_ISOLATION)
                if "error" in obj:
                    raise HostError(_FAILED)
                return obj["result"]
            if obj.get("method") in ("error", "item/started", "item/completed", "turn/completed"):
                raise HostError(_PROTOCOL)

    rpc(1, "initialize", dict(clientInfo=dict(name="agro_medchem", version="2.0"),
                              capabilities=dict(experimentalApi=True)))
    pipe.send(dict(method="initialized", params={}))
    res = rpc(2, "thread/start", dict(
        ephemeral=True, cwd=cwd, approvalPolicy="never", sandbox="read-only",
        isolatedDynamicTools=True, dynamicTools=[], useSearchMcp=False,
        environments=[], selectedCapabilityRoots=[], runtimeWorkspaceRoots=[],
        baseInstructions=_INSTRUCTIONS, developerInstructions=_INSTRUCTIONS))
    thread = res["thread"]
    if (res.get("isolatedDynamicTools") is not True or thread["ephemeral"] is not True
            or thread.get("path") or thread.get("turns")
            or res["instructionSources"] or res["approvalPolicy"] != "never"
            or res["sandbox"] != {"type": "readOnly", "networkAccess": False}):
        raise HostError(_ISOLATION)
    tid = thread["id"]
    state = rpc(3, "mcpServerStatus/list", {"threadId": tid})
    if state.get("nextCursor") or state["data"] != []:
        raise HostError(_ISOLATION)
    answer, active, streamed = "", None, ""
    turn = rpc(4, "turn/start", dict(threadId=tid, environments=[],
                                     input=[dict(type="text", text=prompt)]))["turn"]["id"]
    while True:
        event = pipe.receive()
        method, p = event.get("method"), event.get("params", {})
        if ("id" in event or p.get("threadId", tid) != tid or p.get("turnId", turn) != turn
                or method == "thread/started"):
            raise HostError(_ISOLATION)
        if method in ("item/started", "item/completed"):
            item = p["item"]
            if item["type"] not in ("agentMessage", "reasoning", "userMessage"):
                raise HostError(_ISOLATION)
            if item["type"] != "agentMessage" or item.get("phase") == "commentary":
                continue
            if item.get("memoryCitation") or answer:
                raise HostError(_ISOLATION)
            if method == "item/started":
                active = item["id"]
            else:
                answer = item["text"]
                if active != item["id"] or not answer.startswith(streamed):
                    raise HostError(_PROTOCOL)
                emit(answer[len(streamed):])
                active = None
        elif method == "item/agentMessage/delta" and active and active == p["itemId"]:
            streamed += p["delta"]
            emit(p["delta"])
        elif method == "error" and not p.get("willRetry"):
            raise HostError(_FAILED)
        elif method == "turn/completed":
            if p["turn"]["id"] != turn or p["turn"]["status"] != "completed" or active:
                raise HostError(_FAILED)
            return answer


_CLAUDE = ["-p", "--safe-mode", "--no-session-persistence", "--tools", "",
           "--no-chrome", "--strict-mcp-config", "--disable-slash-commands",
           "--permission-mode", "dontAsk", "--verbose", "--include-partial-messages",
           "--output-format", "stream-json", "--system-prompt", _INSTRUCTIONS]


def _claude(pipe, prompt, emit):
    pipe.send(prompt, last=True)
    init = pipe.receive()
    if (init.get("type") != "system" or init.get("subtype") != "init"
            or init.get("tools") != [] or init.get("mcp_servers") != [] or init.get("skills")):
        raise HostError(_ISOLATION)
    streamed = ""
    while True:
        obj = pipe.receive()
        if obj.get("session_id") != init.get("session_id") or obj.get("type") not in (
                "system", "stream_event", "assistant", "result", "rate_limit_event"):
            raise HostError(_ISOLATION)
        if obj["type"] == "stream_event":
            event = obj["event"]
            if "tool" in event.get("content_block", {}).get("type", ""):
                raise HostError(_ISOLATION)
            if event.get("delta", {}).get("type") == "text_delta":
                delta = event["delta"]["text"]
                streamed += delta
                emit(delta)
        elif obj["type"] == "assistant":
            if any("tool" in part["type"] for part in obj["message"]["content"]):
                raise HostError(_ISOLATION)
        elif obj["type"] == "result":
            if obj.get("is_error") is not False or obj.get("subtype") != "success":
                raise HostError(_FAILED)
            answer = obj["result"]
            if not answer.startswith(streamed):
                raise HostError(_PROTOCOL)
            if pipe.proc.wait(timeout=5):
                raise HostError(_FAILED)
            emit(answer[len(streamed):])
            return answer


def ask(prompt, on_text=None, cancelled=None):
    """Send one UTF-8 prompt over stdin. Never resume another conversation."""
    if not isinstance(prompt, str) or not prompt.strip() or len(prompt) > _MAX_TEXT:
        raise HostError("请提供非空消息，或缩小本次课题上下文。")
    agent = name()
    deadline = time.monotonic() + _TIMEOUT
    _check(cancelled, deadline)
    size = 0

    def emit(chunk):
        nonlocal size
        size += len(chunk)
        if size > _MAX_TEXT:
            raise HostError("回复过长，已停止本次请求。")
        if chunk and on_text:
            on_text(chunk)

    try:
        with tempfile.TemporaryDirectory(prefix="agro-turn-") as cwd:
            options, cmd = _options(cwd), _command(agent)
            _version(cmd, options, agent)
            argv = _codex_args(cmd, options) if agent == "codex" else cmd + _CLAUDE
            _check(cancelled, deadline)
            pipe = _Pipe(argv, options, cancelled, deadline)
            try:
                answer = (_codex(pipe, cwd, prompt, emit) if agent == "codex"
                          else _claude(pipe, prompt, emit))
                _check(cancelled, deadline)
                if not answer.strip():
                    raise HostError(_PROTOCOL)
                return answer
            finally:
                pipe.close()
    except (OSError, subprocess.SubprocessError, ValueError, TypeError, KeyError,
            RecursionError, AttributeError):
        raise HostError(_PROTOCOL) from None
