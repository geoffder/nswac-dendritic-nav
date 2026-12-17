"""Schematic drawings (cell, recording pipettes, stimuli) for the Figure 3 panels.

Drawn in mm on the page (the axes they go in should be scaled 1 data unit = 1 mm), with the pipette, step and
spot shapes, sizes and line widths taken from the first-submission Figure 3 cartoons."""

import numpy as np
from matplotlib.patches import Circle, Polygon, Rectangle

LW = 1.0  # line width (pt)
EDGE = "#231f20"  # soma outline and dendrite colour

# pipette outline (tip first) and its wire, in mm relative to the tip, pointing up and to the right
_PIP = np.array([[0.0, 0.0], [9.135, 4.128], [7.996, 6.046]])
_WIRE = np.cumsum([[12.324, 7.290], [-1.252, -0.728], [0.030, -0.536], [-0.898, 0.583], [0.063, -1.069],
                   [-0.898, 0.583], [-0.177, -0.656], [-1.037, -0.604], [-3.704, -2.197]], axis=0)
_PIP_ANGLE = np.degrees(np.arctan2(*(_PIP[1:].mean(0))[::-1]))  # angle of the pipette's long axis


def _unit(angle):
    return np.array([np.cos(np.radians(angle)), np.sin(np.radians(angle))])


def _rot(pts, angle):
    c, s = np.cos(np.radians(angle)), np.sin(np.radians(angle))
    return pts @ np.array([[c, s], [-s, c]])


def draw_pipette(ax, tip, angle=_PIP_ANGLE):
    """Recording pipette touching `tip` (mm), its long axis at `angle` degrees."""
    rot = angle - _PIP_ANGLE
    ax.add_patch(Polygon(np.asarray(tip) + _rot(_PIP, rot), closed=True, fc="white", ec="black", lw=LW,
                         joinstyle="miter", zorder=5))
    ax.plot(*(np.asarray(tip) + _rot(_WIRE, rot)).T, c="black", lw=LW, solid_joinstyle="miter", zorder=6)


def draw_bowtie(ax, morph, rec_at=600, dend_len=14.9, soma_r=1.764, soma_pip_angle=58, dend_pip_angle=55):
    """Top view of the bowtie cell, soma at the origin. Dendrite angles and the recording site (`rec_at` μm along
    the outermost dendrite of the right hand fan) are to scale; the soma is enlarged. Pipettes on the soma and at
    the dendritic recording site."""
    n, spread = morph["n_per_side"], morph["spread"]
    fan = [spread * ((n - 1) / 2 - k) for k in range(n)]
    for angles in [fan, [180.0 - a for a in fan]]:
        for a in angles:
            ax.plot(*np.array([soma_r * _unit(a), (soma_r + dend_len) * _unit(a)]).T, c=EDGE, lw=LW,
                    solid_capstyle="butt", clip_on=False)
    ax.add_patch(Circle((0, 0), soma_r, fc="black", ec=EDGE, lw=LW, zorder=4))
    draw_pipette(ax, soma_r * 0.8 * _unit(soma_pip_angle), soma_pip_angle)
    rec = soma_r + dend_len * rec_at / morph["dend_len"]
    draw_pipette(ax, rec * _unit(fan[0]), dend_pip_angle)
    ax.set_aspect("equal")
    ax.axis("off")


def draw_step(ax, x0, y0, lw=1.25):
    """Current step icon, starting from its left end at (`x0`, `y0`) mm."""
    xs = x0 + np.array([0, 2.859, 2.859, 7.760, 7.760, 10.456])
    ys = y0 + np.array([0, 0, 3.979, 3.979, 0, 0])
    ax.plot(xs, ys, c="black", lw=lw, solid_capstyle="projecting", solid_joinstyle="miter")


def draw_spot(ax, x0, y0, size=9.71, spot_d=4.89):
    """Light spot icon: white disc on a black square with its lower left corner at (`x0`, `y0`) mm."""
    ax.add_patch(Rectangle((x0, y0), size, size, fc="black", ec="none"))
    ax.add_patch(Circle((x0 + size / 2, y0 + size / 2), spot_d / 2, fc="white", ec="none"))


def draw_dend_spot(ax, morph, at, radius, dend_len=14.9, soma_r=1.764, fc="#f7e48c"):
    """Light spot drawn to scale over the cell of `draw_bowtie` (same `dend_len` and `soma_r`), centred `at` μm
    along the outermost dendrite of the right hand fan, with `radius` in μm. Drawn below the dendrites."""
    n, spread = morph["n_per_side"], morph["spread"]
    mm_per_um = dend_len / morph["dend_len"]
    centre = (soma_r + at * mm_per_um) * _unit(spread * (n - 1) / 2)
    ax.add_patch(Circle(centre, radius * mm_per_um, fc=fc, ec="none", zorder=0))
