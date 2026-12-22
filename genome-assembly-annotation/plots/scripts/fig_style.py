"""Names, colours and font of shared/scripts/setup.R for the Python figure scripts.

load(path)          style.json (written by style_json.R) as a dict; also sets the matplotlib font
save(fig, prefix)   <prefix>.png (300 dpi) and <prefix>.pdf
"""
import json

import matplotlib
matplotlib.use('Agg')
from matplotlib import font_manager  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402


def load(path):
    with open(path) as fh:
        style = json.load(fh)
    font_files = style['font']['files']
    for file in font_files.values():
        font_manager.fontManager.addfont(file)
    family = font_manager.FontProperties(fname=font_files['plain']).get_name()
    plt.rcParams.update({
        'font.family': family,
        'font.size': 8,
        'text.color': style['col']['ink'],
        'mathtext.fontset': 'custom',
        'mathtext.rm': family,
        'mathtext.it': f'{family}:italic',
        'mathtext.bf': f'{family}:bold',
        'pdf.fonttype': 42,
        'svg.fonttype': 'none',
    })
    return style


def save(fig, prefix, **kwargs):
    fig.savefig(prefix + '.png', dpi=300, facecolor='white', **kwargs)
    fig.savefig(prefix + '.pdf', facecolor='white', **kwargs)
