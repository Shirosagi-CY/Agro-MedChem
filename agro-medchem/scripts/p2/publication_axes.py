"""Common style for the numerical axes of offline Matplotlib figures."""
def numeric_y(ax):
    from matplotlib.ticker import AutoMinorLocator
    ax.grid(False, which='both')
    ax.yaxis.set_minor_locator(AutoMinorLocator(2))
    ax.tick_params(axis='y', which='major', length=4, width=1, direction='out')
    ax.tick_params(axis='y', which='minor', length=2, width=1, direction='out')
