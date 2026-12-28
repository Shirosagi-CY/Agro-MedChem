"""Structure identity and comparisons for measured compounds. No file names or assay data."""
from functools import lru_cache
from math import isfinite
import re

from rdkit import Chem
from rdkit.Chem import Crippen, Descriptors, Lipinski, rdMolDescriptors, rdPartialCharges
from rdkit.Chem.Draw import rdMolDraw2D


def _read(smiles):
    if not isinstance(smiles, str) or not smiles.strip():
        raise ValueError("请填写 SMILES。")
    s = smiles.strip()
    if not s.isascii() or not s.isprintable() or any(c.isspace() for c in s):
        raise ValueError("SMILES 列只接受一个结构，编号和注释请分列。")
    if "." in s:
        raise ValueError("多组分 SMILES 需先确认所测化学形式，不能自动拆盐。")
    p = Chem.SmilesParserParams()
    p.parseName = False
    p.allowCXSMILES = False
    m = Chem.MolFromSmiles(s, p)
    if not m or not m.GetNumHeavyAtoms() or any(not a.GetAtomicNum() for a in m.GetAtoms()):
        raise ValueError("请核对元素、价态和环闭合。仅接受具体分子的 SMILES。")
    if any(a.GetAtomMapNum() for a in m.GetAtoms()):
        for a in m.GetAtoms():
            a.SetAtomMapNum(0)
        Chem.AssignStereochemistry(m, cleanIt=True, force=True)
    canonical = Chem.MolToSmiles(m, isomericSmiles=True)
    if s.count("@") and len(re.findall(r"@@?", s)) != len(re.findall(r"@@?", canonical)):
        raise ValueError("存在未保留的立体标记，请先核对手性中心及其取代基。")
    if re.search(r"[/\\]", s) and not re.search(r"[/\\]", canonical):
        raise ValueError("双键方向标记未保留，请核对 E/Z 写法。")
    return canonical


@lru_cache(maxsize=512)
def _labels(canonical):
    # The local indices are display references only, never a 3D atom mapping.
    m = Chem.MolFromSmiles(canonical)
    labels, warnings = [], []
    sites = Chem.FindPotentialStereo(m)
    if any(a.GetNumRadicalElectrons() for a in m.GetAtoms()):
        warnings.append("含自由基，需核对所测化学形式与自旋。")
    failed = False
    try:
        Chem.AssignCIPLabels(m, maxRecursiveIterations=1250000)
    except RuntimeError:
        failed = True
    for site in sites:
        i = site.centeredOn
        if site.type == Chem.StereoType.Atom_Tetrahedral:
            item = m.GetAtomWithIdx(i)
            name = item.GetSymbol() + " #" + str(i + 1)
        elif site.type == Chem.StereoType.Bond_Double:
            item = m.GetBondWithIdx(i)
            name = "#%d=#%d" % (item.GetBeginAtomIdx() + 1, item.GetEndAtomIdx() + 1)
        else:
            warnings.append("有常规四面体和双键以外的立体单元，需人工核对。")
            continue
        if site.specified != Chem.StereoSpecified.Specified:
            tag = "未指定"
            warnings.append(name + " 的立体构型未指定。")
        elif failed or not item.HasProp("_CIPCode"):
            tag = "待核对"
            warnings.append(name + " 无法可靠标注 CIP。")
        else:
            tag = item.GetProp("_CIPCode")
        labels.append(name + " " + tag)
    return ("规范 SMILES 顺序 " + "、".join(labels) if labels else "未检出常规立体中心或 E/Z 双键",
            tuple(warnings))


def standard(smiles):
    canonical = _read(smiles)
    stereo, warnings = _labels(canonical)
    return dict(canonical=canonical, stereo=stereo, warnings=list(warnings))


def details(smiles):
    """RDKit 2D properties. Gasteiger bounds refer to heavy atoms only."""
    m = Chem.MolFromSmiles(_read(smiles))
    result = dict(mw=Descriptors.MolWt(m), clogp=Crippen.MolLogP(m), mr=Crippen.MolMR(m),
                  tpsa=rdMolDescriptors.CalcTPSA(m), hbd=Lipinski.NumHDonors(m),
                  hba=Lipinski.NumHAcceptors(m), rotatable=rdMolDescriptors.CalcNumRotatableBonds(m),
                  aromatic_rings=rdMolDescriptors.CalcNumAromaticRings(m),
                  aromatic_atoms=sum(a.GetIsAromatic() for a in m.GetAtoms()),
                  fsp3=rdMolDescriptors.CalcFractionCSP3(m), formal_charge=Chem.GetFormalCharge(m),
                  heavy_atoms=m.GetNumHeavyAtoms())
    try:
        rdPartialCharges.ComputeGasteigerCharges(m, throwOnParamFailure=True)
        charges = [float(a.GetProp("_GasteigerCharge")) for a in m.GetAtoms() if a.GetAtomicNum() > 1]
        if charges and all(map(isfinite, charges)):
            result.update(charge_min=min(charges), charge_max=max(charges))
    except (ValueError, RuntimeError, OverflowError):
        pass
    return result


def _flat(m):
    copy = Chem.Mol(m)
    Chem.RemoveStereochemistry(copy)
    return Chem.MolToSmiles(copy)  # preserve isotope labels


def _mirror(m):
    copy = Chem.Mol(m)
    for a in copy.GetAtoms():
        if a.GetChiralTag() in (Chem.ChiralType.CHI_TETRAHEDRAL_CW, Chem.ChiralType.CHI_TETRAHEDRAL_CCW):
            a.InvertChirality()
    return Chem.MolToSmiles(copy)


def _ignore_ez(m):
    copy = Chem.Mol(m)
    for b in copy.GetBonds():
        b.SetBondDir(Chem.BondDir.NONE)
        b.SetStereo(Chem.BondStereo.STEREONONE)
    return Chem.MolToSmiles(copy)


_GROUPS = {
    "H": "氢", "*F": "氟", "*Cl": "氯", "*Br": "溴", "*I": "碘", "*C": "甲基", "*CC": "乙基",
    "*CCC": "正丙基", "*C(C)C": "异丙基", "*C(C)(C)C": "叔丁基", "*C(F)(F)F": "三氟甲基",
    "*OC(F)(F)F": "三氟甲氧基", "*O": "羟基", "*CO": "羟甲基", "*OC": "甲氧基",
    "*OCC": "乙氧基", "*N": "氨基", "*NC": "甲氨基", "*N(C)C": "二甲氨基",
    "*C#N": "氰基", "*[N+](=O)[O-]": "硝基", "*C(=O)O": "羧基", "*C(N)=O": "氨甲酰基",
    "*C(C)=O": "乙酰基", "*NC(C)=O": "乙酰氨基", "*c1ccccc1": "苯基", "*Cc1ccccc1": "苄基",
    "*SC": "甲硫基", "*C(F)F": "二氟甲基", "*C(F)(F)Cl": "氯二氟甲基"
}


def _group(fragment):
    return _GROUPS.get(fragment, "片段 " + fragment)


def _effects(before, after, aromatic_carbon):
    """Qualitative descriptors, never an activity ranking or an additive model."""
    def electronic(group):
        if group in ("*Cl", "*F", "*Br", "*I"):
            return "诱导吸电子，且可能有共振给电子作用" if aromatic_carbon else "诱导吸电子"
        if group in ("*C(F)(F)F", "*C(F)F", "*C(F)(F)Cl"):
            return "诱导吸电子"
        if not aromatic_carbon:
            return ""
        if group in ("*C#N", "*[N+](=O)[O-]", "*C(=O)O", "*C(N)=O", "*C(C)=O"):
            return "具有吸电子倾向"
        if group in ("*N", "*NC", "*N(C)C", "*O", "*OC", "*OCC"):
            return "可能向芳环共振给电子"
        if group in ("*C", "*CC", "*CCC", "*C(C)C", "*C(C)(C)C"):
            return "通常弱给电子"
        return ""
    parts = []
    a, b = electronic(before), electronic(after)
    if a and a == b:
        parts.append("两种取代基均" + a)
    else:
        parts.extend(_group(group) + effect for group, effect in ((before, a), (after, b)) if effect)
    if before == "H" or after == "H":
        parts.append("替换处的空间占据可能" + ("增加" if before == "H" else "减小"))
    else:
        for series in (("*F", "*Cl", "*Br", "*I"), ("*C", "*CC", "*C(C)C", "*C(C)(C)C")):
            if before in series and after in series:
                parts.append("连接处的空间占据可能" + ("增加" if series.index(before) < series.index(after) else "减小"))
    if not parts:
        return "片段的电性与位阻变化需结合共轭路径和局部空间环境判断。"
    return "，".join(parts) + "。实际效应取决于共轭路径和局部空间环境，不能据此单独解释活性。"


def _cut(m, bond):
    """Acyclic cut, returning both components with their attachment stars."""
    split = Chem.FragmentOnBonds(m, [bond.GetIdx()], dummyLabels=[(0, 0)])
    parts = Chem.GetMolFrags(split, asMols=True, sanitizeFrags=False)
    return [(x.GetNumHeavyAtoms(), Chem.MolToSmiles(x)) for x in parts]


@lru_cache(maxsize=256)
def _contexts(s):
    m = Chem.MolFromSmiles(s)
    n = m.GetNumHeavyAtoms()
    options = {}
    # Retain a single connected scaffold carrying at least 60% of each structure.
    for b in m.GetBonds():
        if b.IsInRing() or b.GetBondType() != Chem.BondType.SINGLE:
            continue
        parts = _cut(m, b)
        for i, (count, key) in enumerate(parts):
            if count >= 3 and 5 * count >= 3 * n:
                options[key] = (count, parts[1-i][1])
    # A hydrogen is a valid substituent, including on secondary amines and [nH].
    for a in m.GetAtoms():
        if a.GetTotalNumHs() and n >= 3:
            c = Chem.AddHs(m, onlyOnAtoms=[a.GetIdx()])
            c.GetAtomWithIdx(m.GetNumAtoms()).SetAtomicNum(0)
            options[Chem.MolToSmiles(Chem.RemoveHs(c))] = (n, "H")
    return options


def _positions(m):
    """Conservative ortho/meta/para assignment for a disubstituted benzene."""
    for ring in m.GetRingInfo().AtomRings():
        if len(ring) != 6 or not all(m.GetAtomWithIdx(i).GetAtomicNum() == 6 and
                                    m.GetAtomWithIdx(i).GetIsAromatic() for i in ring):
            continue
        edges = [(i, b) for i in ring for b in m.GetAtomWithIdx(i).GetBonds()
                 if b.GetOtherAtomIdx(i) not in ring]
        if len(edges) != 2 or any(b.IsInRing() or b.GetBondType() != Chem.BondType.SINGLE for _, b in edges):
            continue
        groups = []
        for i, b in edges:
            if m.GetAtomWithIdx(b.GetOtherAtomIdx(i)).GetAtomicNum() == 0:
                groups.append("*")
            else:
                # Preserve the component containing the outside substituent.
                j = b.GetOtherAtomIdx(i)
                split = Chem.FragmentOnBonds(m, [b.GetIdx()], dummyLabels=[(0, 0)])
                ids = []
                parts = Chem.GetMolFrags(split, asMols=True, sanitizeFrags=False, fragsMolAtomMapping=ids)
                groups.append(next(Chem.MolToSmiles(part) for part, indexes in zip(parts, ids) if j in indexes))
        d = abs(ring.index(edges[0][0]) - ring.index(edges[1][0]))
        if d:
            yield tuple(sorted(groups)), {1: "邻位", 2: "间位", 3: "对位"}[min(d, 6-d)]


def _change(a, b, x, y):
    left, right = _contexts(a), _contexts(b)
    candidates = sorted(set(left).intersection(right), key=lambda k: (-left[k][0], k))
    if candidates:
        k = candidates[0]
        if len(candidates) > 1 and left[candidates[1]][0] == left[k][0]:
            return "other", "存在多个等大的单连接点匹配，不能唯一定位取代基。"
        context = Chem.MolFromSmiles(k)
        at = next(atom for atom in context.GetAtoms() if not atom.GetAtomicNum()).GetNeighbors()[0]
        symbol = {"C": "碳", "N": "氮", "O": "氧", "S": "硫"}.get(at.GetSymbol(), at.GetSymbol())
        where = ("芳香" if at.GetIsAromatic() else "") + symbol + "原子上"
        for groups, position in _positions(context):
            if "*" in groups:
                ref = groups[1] if groups[0] == "*" else groups[0]
                where = "苯环上相对" + _group(ref) + "的" + position
        first, second = left[k][1], right[k][1]
        change = "%s，%s → %s（单连接点片段变化，保留 %d 个重原子）。" % (
            where, _group(first), _group(second), left[k][0])
        return "substitution", change + _effects(first, second, at.GetIsAromatic() and at.GetAtomicNum() == 6)
    before, after = dict(_positions(x)), dict(_positions(y))
    for groups in sorted(before.keys() & after.keys()):
        if before[groups] != after[groups]:
            change = "苯环上%s与%s的相对位置由%s变为%s。" % (
                _group(groups[0]), _group(groups[1]), before[groups], after[groups])
            return "other", change + "位置变化可能改变取代基间的位阻和共振传递，需结合局部构象与共轭路径判断。"
    return "other", "未找到足够大的单连接点共同骨架，需结合结构图核对多处差异。"


def pair(a_smiles, b_smiles):
    a, b = _read(a_smiles), _read(b_smiles)
    sa, wa = _labels(a)
    sb, wb = _labels(b)
    warnings = ["前者" + w for w in wa] + ["后者" + w for w in wb]
    x, y = Chem.MolFromSmiles(a), Chem.MolFromSmiles(b)
    if _flat(x) != _flat(y):
        kind, description = _change(a, b, x, y)
        if any(a.GetChiralTag() != Chem.ChiralType.CHI_UNSPECIFIED for m in (x,y) for a in m.GetAtoms()):
            warnings.append("取代基变化可能改变 CIP 优先级，不能仅由 R/S 标签推断局部构型反转。")
    elif warnings:
        kind, description = "uncertain", "连接关系相同，立体信息或化学形式需核对。"
    elif a == b:
        kind, description = "same", "规范异构 SMILES 相同，需核对样品批次及编号。"
    elif _mirror(x) == b:
        kind, description = "enantiomer", "对映体，四面体手性整体反转。"
    elif _ignore_ez(x) == _ignore_ez(y):
        kind, description = "ez", "连接关系和四面体构型一致，双键 E/Z 构型不同。"
    else:
        kind, description = "diastereomer", "连接关系相同，构型不同且互非镜像，属于非对映异构体。"
    if kind in ("enantiomer", "ez", "diastereomer"):
        description += sa + " → " + sb + "。"
    return dict(kind=kind, summary=description, warnings=warnings)


def svg(smiles):
    """Only RDKit-generated paths from strict SMILES, no external labels or metadata."""
    m = Chem.MolFromSmiles(_read(smiles))
    draw = rdMolDraw2D.MolDraw2DSVG(360, 208)
    draw.drawOptions().padding = .08
    draw.DrawMolecule(m)
    draw.FinishDrawing()
    source = draw.GetDrawingText()
    return source[source.index("<svg"):].strip()
