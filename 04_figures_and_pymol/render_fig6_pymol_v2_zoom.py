from pymol import cmd
import os, sys, time, math, random
import numpy as np

W = '/home/user/ntmd_runs/A案_MD_batch2/postproc_20261225'
PDB = os.path.join(W, 'pdb')
OUT = os.path.join(W, 'pymol_renders')        # overview + overlay (unchanged v1)
OUT2 = os.path.join(W, 'pymol_renders_v2')    # publication-grade zoom (v2)
os.makedirs(OUT, exist_ok=True)
os.makedirs(OUT2, exist_ok=True)

SYS = [
    ('val_ca12', 'MOL'),
    ('val_ca2', 'COX'),
    ('val_ca4', 'MOL'),
    ('val_ptgs2', 'MOL'),
]

# key mechanism / high-energy residues to label (intersect with 4 A pocket, see solve)
KEY_RESI = {
    'val_ca12': [92, 94, 96, 106, 119, 121, 143, 198, 199, 200, 209],
    'val_ca2':  [64, 92, 94, 96, 106, 119, 121, 131, 198, 199, 200, 209],
    'val_ca4':  [89, 91, 93, 118, 119, 120, 189, 190, 191, 200],
    'val_ptgs2': [57, 320, 321, 323, 353, 481, 486, 490, 491, 494, 495, 498],
}
ROT_Y = {'val_ptgs2': 12.0}   # small y-rotation to de-overlap Ser321/Ser498/Ala495 vs Val491/Gly494

# ---- calibrated 2D projection / label layout constants (PyMOL 3.1.0, 2000x1600 ray) ----
# Measured on single-label probes (scripts/calib_single.py, val_ca12 view, buffer 5.2):
#   offset (0,0)          -> label ink box centred on projected CA
#   sx > 0                -> ink LEFT  edge at ax + k*sx - PAD_L   (label sits right of anchor)
#   sx < 0                -> ink RIGHT edge at ax + k*sx + PAD_R   (label sits left of anchor)
#   sy > 0                -> ink BOTTOM edge at ay - k*sy - PAD_B  (label sits above anchor)
#   sy < 0                -> ink TOP    edge at ay - k*sy + PAD_T  (label sits below anchor)
#   k = K_RATIO * (F_PX / (D - cz))   with K_RATIO = 0.313
IMW, IMH = 2000, 1600
F_PX = 4544.21      # px = IMW/2 + F_PX * camx/(D - camz)
K_RATIO = 0.313     # calibrated label_position offset (A) -> px factor
BOX_H = 36.0        # label box height px at label_size 14 (ink 33)
PAD_L, PAD_R = 3.0, 2.0
PAD_B, PAD_T = 0.5, 2.0
GAP_X, GAP_Y = 28.0, 18.0
SAFE_X0, SAFE_X1 = 0.08 * IMW, 0.92 * IMW
SAFE_Y0, SAFE_Y1 = 0.08 * IMH, 0.92 * IMH


def label_width(text):
    # proportional DejaVu Sans at label_size 14: 5-char ~138 px, 6-char ~175-181 px;
    # deliberately conservative (+6 px) so predicted boxes never under-estimate.
    return 36.0 * len(text) - 34.0


def define_colors():
    cmd.set_color('steelblue', [0.2745, 0.5098, 0.7059])
    cmd.set_color('aquamarine', [0.4980, 1.0000, 0.8314])
    cmd.set_color('tv_yellow', [1.0000, 1.0000, 0.0000])


def prep_base(pdb_path, ligname):
    cmd.reinitialize()
    define_colors()
    cmd.load(pdb_path, 'sys')
    cmd.remove('resn SOL or resn NA or resn CL')
    cmd.hide('everything')
    cmd.bg_color('white')
    cmd.set('ray_opaque_background', 1)
    cmd.set('ray_shadows', 0)
    cmd.set('antialias', 2)
    cmd.set('ambient', 0.35)
    cmd.set('specular', 0.25)
    cmd.set('cartoon_fancy_helices', 1)
    cmd.set('surface_quality', 1)
    cmd.set('stick_quality', 20)
    cmd.set('sphere_quality', 3)

    lig = 'resn %s and not name ZN' % ligname
    zn = 'resn ZN or (resn %s and name ZN)' % ligname
    cmd.select('lig', lig)
    cmd.select('zn', zn)
    return lig, zn


def color_protein():
    cmd.alter('polymer.protein', 'b = resv')
    try:
        cmd.spectrum('b', 'firebrick white slate', 'polymer.protein')
    except Exception as e:
        print('spectrum fallback:', e, flush=True)
        cmd.color('white', 'polymer.protein')
        cmd.color('firebrick', 'polymer.protein and ss H')
        cmd.color('slate', 'polymer.protein and ss S')


def render_overview(name, ligname):
    """Old overview rendering, unchanged; writes to pymol_renders/."""
    lig, zn = prep_base(os.path.join(PDB, name + '_r1.pdb'), ligname)
    cmd.show('cartoon', 'polymer.protein')
    color_protein()
    cmd.show('sticks', 'lig and not elem H')
    cmd.color('tv_yellow', 'lig and elem C')
    cmd.color('blue', 'lig and elem N')
    cmd.color('red', 'lig and elem O')
    cmd.color('orange', 'lig and elem S')
    cmd.set('stick_radius', 0.20, 'lig and not elem H')
    if cmd.count_atoms('zn'):
        cmd.show('spheres', 'zn')
        cmd.color('steelblue', 'zn')
        cmd.set('sphere_scale', 0.42, 'zn')
    cmd.show('surface', 'polymer.protein')
    cmd.set('surface_color', 'white', 'polymer.protein')
    cmd.set('transparency', 0.82)
    cmd.set('transparency_mode', 2)
    cmd.orient('polymer.protein')
    cmd.zoom('polymer.protein', 2)
    cmd.ray(2000, 1600)
    cmd.png(os.path.join(OUT, name + '_overview.png'), dpi=600)
    print('%s overview done' % name, flush=True)


# ---------------- label layout helpers (camera-plane 2D) ----------------
def get_view_arrays():
    v = cmd.get_view()
    V = np.array(v, float)
    R = V[0:9].reshape(3, 3)
    o = V[12:15]
    D = -V[11]
    return V, R, o, D


def project_xyz(p, R, o, D):
    c = R.T @ (np.array(p, float) - o)
    px = IMW / 2.0 + F_PX * c[0] / (D - c[2])
    py = IMH / 2.0 - F_PX * c[1] / (D - c[2])
    return px, py, c[2]


def label_center(anchor, sx, sy, k, w, h=BOX_H):
    """Pixel centre of the label ink box for label_position offsets (sx, sy) [calibrated]."""
    ax, ay = anchor
    if sx > 1e-9:
        cx = ax + k * sx - PAD_L + w / 2.0
    elif sx < -1e-9:
        cx = ax + k * sx + PAD_R - w / 2.0
    else:
        cx = ax
    if sy > 1e-9:
        cy = ay - k * sy - PAD_B - h / 2.0
    elif sy < -1e-9:
        cy = ay - k * sy + PAD_T + h / 2.0
    else:
        cy = ay
    return cx, cy


def box_dist(px, py, box):
    x0, y0, x1, y1 = box
    dx = max(x0 - px, 0.0, px - x1)
    dy = max(y0 - py, 0.0, py - y1)
    return math.hypot(dx, dy)


W_MARGIN = 30000.0     # per px outside 8% safe frame (hard priority)
W_EXCL = 1.2           # per px^2 overlap with ligand/Zn box (soft: keep sticks readable, never block separation)
W_PAIR_MIN = 25000.0   # per px of box-gap shortfall (hard priority)
W_PAIR_AREA = 40.0
W_ANCHOR = 0.25        # per px distance from own CA (prefer short displacements)


def unary_cost(cx, cy, w, ax, ay, excl_boxes, h=BOX_H):
    x0, y0, x1, y1 = cx - w / 2.0, cy - h / 2.0, cx + w / 2.0, cy + h / 2.0
    E = 0.0
    # 8 % safe margins (with 4 px extra slack)
    E += W_MARGIN * (max(0.0, SAFE_X0 + 4 - x0) + max(0.0, x1 - (SAFE_X1 - 4)) +
                     max(0.0, SAFE_Y0 + 4 - y0) + max(0.0, y1 - (SAFE_Y1 - 4)))
    # ligand / Zn exclusion rectangles
    for (ex0, ey0, ex1, ey1) in excl_boxes:
        ox = min(x1, ex1) - max(x0, ex0)
        oy = min(y1, ey1) - max(y0, ey0)
        if ox > 0 and oy > 0:
            E += W_EXCL * ox * oy
    # stay reasonably close to own CA so the label clearly belongs to its residue
    E += W_ANCHOR * math.hypot(cx - ax, cy - ay)
    return E


def pair_cost(ci, wi, cj, wj):
    dx = abs(ci[0] - cj[0])
    dy = abs(ci[1] - cj[1])
    ox = (wi + wj) / 2.0 + GAP_X - dx
    oy = BOX_H + GAP_Y - dy
    if ox > 0 and oy > 0:
        return W_PAIR_MIN * min(ox, oy) + W_PAIR_AREA * ox * oy
    return 0.0


def solve_layout(anchors, texts, ks, excl_boxes, seed=42):
    n = len(texts)
    widths = [label_width(t) for t in texts]
    # candidate offsets (Angstrom in label_position camera space); keep <= 6 A (~90 px)
    mags = (0.8, 1.2, 1.7, 2.2, 2.8, 3.4, 4.1, 4.9, 5.8)
    vals = [0.0] + [s * d for s in (1, -1) for d in mags]
    cands = []
    for i in range(n):
        cl = []
        for sx in vals:
            for sy in vals:
                cx, cy = label_center(anchors[i], sx, sy, ks[i], widths[i])
                cl.append((sx, sy, cx, cy, unary_cost(cx, cy, widths[i], anchors[i][0], anchors[i][1], excl_boxes)))
        cands.append(cl)

    def total(state):
        E = sum(cands[i][state[i]][4] for i in range(n))
        for i in range(n):
            ci = cands[i][state[i]]
            for j in range(i + 1, n):
                cj = cands[j][state[j]]
                E += pair_cost(ci[2:4], widths[i], cj[2:4], widths[j])
        return E

    rng = random.Random(seed)
    best_state, best_E = None, None
    zero_idx = vals.index(0.0) * len(vals) + vals.index(0.0)
    for restart in range(8):
        if restart == 0:
            state = [zero_idx] * n
        else:
            state = [rng.randrange(len(cands[i])) for i in range(n)]
        cur_E = total(state)
        for _ in range(30):
            changed = False
            for i in range(n):
                ci_cur = cands[i][state[i]]
                other_E = 0.0
                for j in range(n):
                    if j == i:
                        continue
                    cj = cands[j][state[j]]
                    other_E += pair_cost(ci_cur[2:4], widths[i], cj[2:4], widths[j])
                base_E = cur_E - ci_cur[4] - other_E
                best_idx, best_val = state[i], cur_E
                for idx, c in enumerate(cands[i]):
                    e = base_E + c[4]
                    for j in range(n):
                        if j == i:
                            continue
                        cj = cands[j][state[j]]
                        e += pair_cost(c[2:4], widths[i], cj[2:4], widths[j])
                        if e >= best_val:
                            break
                    if e < best_val - 1e-9:
                        best_val = e
                        best_idx = idx
                if best_idx != state[i]:
                    state[i] = best_idx
                    cur_E = best_val
                    changed = True
            if not changed:
                break
        if best_E is None or cur_E < best_E:
            best_E = cur_E
            best_state = list(state)
    sol = []
    for i in range(n):
        sx, sy, cx, cy, _u = cands[i][best_state[i]]
        sol.append(((sx, sy), (cx, cy)))
    return [s[0] for s in sol], [s[1] for s in sol], widths, best_E


def qc_layout(texts, anchors, centers, widths, resis=None):
    lines = []
    n = len(texts)
    min_xsep = 1e9
    min_ysep = 1e9
    ok = True
    boxes = []
    for i in range(n):
        w = widths[i]
        cx, cy = centers[i]
        x0, y0, x1, y1 = cx - w / 2, cy - BOX_H / 2, cx + w / 2, cy + BOX_H / 2
        boxes.append((x0, y0, x1, y1))
        inside = (x0 >= SAFE_X0 and x1 <= SAFE_X1 and y0 >= SAFE_Y0 and y1 <= SAFE_Y1)
        if not inside:
            ok = False
        lines.append('LABEL %-7s resi=%-4s anchor=(%.1f,%.1f) center=(%.1f,%.1f) box=(%.1f,%.1f,%.1f,%.1f) margin_ok=%s' %
                     (texts[i], (resis[i] if resis else -1), anchors[i][0], anchors[i][1], cx, cy, x0, y0, x1, y1, inside))
    for i in range(n):
        for j in range(i + 1, n):
            xi0, yi0, xi1, yi1 = boxes[i]
            xj0, yj0, xj1, yj1 = boxes[j]
            sx_sep = max(xj0 - xi1, xi0 - xj1)
            sy_sep = max(yj0 - yi1, yi0 - yj1)
            min_xsep = min(min_xsep, sx_sep)
            min_ysep = min(min_ysep, sy_sep)
            sep = max(sx_sep, sy_sep)
            need = GAP_X if sx_sep >= sy_sep else GAP_Y
            if sep < min(12.0, need):
                ok = False
                lines.append('OVERLAP %s vs %s sep=%.1f (x=%.1f y=%.1f)' % (texts[i], texts[j], sep, sx_sep, sy_sep))
    lines.append('MIN_XSEP_PX=%.1f MIN_YSEP_PX=%.1f' % (min_xsep, min_ysep))
    lines.append('MARGIN_SAFE_X=%.0f-%.0f Y=%.0f-%.0f' % (SAFE_X0, SAFE_X1, SAFE_Y0, SAFE_Y1))
    lines.append('QC_%s' % ('PASS' if ok else 'FAIL'))
    return ok, lines


def render_zoom(name, ligname):
    """Publication-grade pocket close-up (v2): standardized residue names, key-residue-only
    labels, pixel-accurate anti-overlap layout, 8% safe margins. Writes pymol_renders_v2/."""
    t0 = time.time()
    lig, zn = prep_base(os.path.join(PDB, name + '_r1.pdb'), ligname)
    n_zn = cmd.count_atoms('zn')
    print('%s (zoom v2) lig=%d zn=%d' % (name, cmd.count_atoms('lig'), n_zn), flush=True)

    cmd.hide('surface')
    cmd.show('surface', 'polymer.protein')
    cmd.set('surface_color', 'white', 'polymer.protein')
    cmd.set('transparency', 0.72)
    cmd.set('transparency_mode', 2)
    cmd.select('pocket', 'byres (polymer.protein within 4.0 of (lig))')
    cmd.create('pocket_obj', 'pocket and not elem H and not (name N+C+O)')
    cmd.hide('everything', 'pocket_obj')
    cmd.show('sticks', 'pocket_obj')
    cmd.color('aquamarine', 'pocket_obj')
    cmd.set('stick_radius', 0.12, 'pocket_obj')
    # ligand sticks + Zn sphere (same style as overview/legacy zoom)
    cmd.show('sticks', 'lig and not elem H')
    cmd.color('tv_yellow', 'lig and elem C')
    cmd.color('blue', 'lig and elem N')
    cmd.color('red', 'lig and elem O')
    cmd.color('orange', 'lig and elem S')
    cmd.set('stick_radius', 0.20, 'lig and not elem H')
    if n_zn:
        cmd.show('spheres', 'zn')
        cmd.color('steelblue', 'zn')
        cmd.set('sphere_scale', 0.42, 'zn')
    if n_zn:
        cmd.distance('coord', 'zn', 'not (zn or resn SOL or resn NA or resn CL)', 2.6, mode=0)
        cmd.color('steelblue', 'coord')
        cmd.set('dash_gap', 0.28)
        cmd.set('dash_length', 0.28)
        cmd.set('dash_radius', 0.07)
        cmd.hide('labels', 'coord')
    cmd.distance('hb', 'lig', 'pocket', 3.5, mode=2)
    cmd.color('tv_yellow', 'hb')
    cmd.set('dash_gap', 0.28, 'hb')
    cmd.set('dash_length', 0.28, 'hb')
    cmd.set('dash_radius', 0.07, 'hb')
    cmd.hide('labels', 'hb')

    # ---- key residues actually present in the 4 A pocket ----
    pocket_res = []
    cmd.iterate('pocket and name CA', 'pocket_res.append(resv)', space={'pocket_res': pocket_res})
    pocket_set = set(int(x) for x in pocket_res)
    key = [r for r in KEY_RESI[name] if r in pocket_set]
    missing = [r for r in KEY_RESI[name] if r not in pocket_set]
    print('  key resi: %s | missing from pocket: %s' % (key, missing), flush=True)

    # standard residue names (HID/HIE/HIP -> His; others Capitalized 3-letter)
    cmd.select('label_res', 'pocket and resi ' + '+'.join(str(r) for r in key))
    cmd.label('pocket and name CA and (resi ' + '+'.join(str(r) for r in key) + ')',
              '"%s%s" % (("His" if resn in ("HID","HIE","HIP") else resn[0]+resn[1:].lower()), resi)')
    cmd.set('float_labels', 1)
    cmd.set('label_size', 14)
    cmd.set('label_font_id', 7)
    cmd.set('label_color', 'slate')
    cmd.set('label_outline_color', 'white')

    cmd.hide('cartoon', 'polymer.protein')
    cmd.zoom('lig or zn or label_res', buffer=5.2)
    if name in ROT_Y:
        cmd.turn('y', ROT_Y[name])
        cmd.zoom('lig or zn or label_res', buffer=5.2)

    # ---- camera-plane projection of label anchors and centers ----
    V, R, o, D = get_view_arrays()
    anchors = []
    texts = []
    ks = []
    for r in key:
        sel = 'pocket and name CA and resi %d' % r
        coords = cmd.get_coords(sel)
        if coords is None:
            continue
        px, py, cz = project_xyz(coords[0], R, o, D)
        resn = cmd.get_model(sel).atom[0].resn
        rn = 'His' if resn.upper() in ('HID', 'HIE', 'HIP') else resn[0] + resn[1:].lower()
        texts.append('%s%d' % (rn, r))
        anchors.append((px, py))
        ks.append(K_RATIO * F_PX / (D - cz))

    def sel_center_xyz(sel):
        c = cmd.get_coords(sel)
        if c is None:
            return None
        return c.mean(axis=0)

    excl_boxes = []
    for sel_ex, expand in (('lig', 12.0), ('zn', 14.0)):
        c = cmd.get_coords(sel_ex)
        if c is None or len(c) == 0:
            continue
        pr = np.array([project_xyz(p, R, o, D)[:2] for p in c])
        excl_boxes.append((pr[:, 0].min() - expand, pr[:, 1].min() - expand,
                           pr[:, 0].max() + expand, pr[:, 1].max() + expand))
    state, centers, widths, E = solve_layout(anchors, texts, ks, excl_boxes, seed=42)
    ok, lines = qc_layout(texts, anchors, centers, widths, resis=key[:len(texts)])
    print('\n'.join('  ' + l for l in lines), flush=True)

    # apply label_position (per residue), as requested: [dx, dy, 2.0]
    for i, r in enumerate(key):
        sel = 'pocket and name CA and resi %d' % r
        cmd.set('label_position', [float(state[i][0]), float(state[i][1]), 2.0], sel)

    # all pocket atoms (sticks) should stay inside frame as well
    allp = cmd.get_coords('pocket')
    if allp is not None:
        proj = np.array([project_xyz(p, R, o, D)[:2] for p in allp])
        px0, px1 = proj[:, 0].min(), proj[:, 0].max()
        py0, py1 = proj[:, 1].min(), proj[:, 1].max()
        print('  pocket_atom_bbox_px=(%.0f,%.0f)-(%.0f,%.0f) [frame %dx%d]' % (px0, py0, px1, py1, IMW, IMH), flush=True)

    tag = 'OK' if ok else 'CHECK'
    print('  layout_%s energy=%.1f (%.1fs)' % (tag, E, time.time() - t0), flush=True)

    # ---- two-layer ray render + synthesized white halo ----
    # PyMOL 3.1's ray tracer depth-tests labels (float_labels is GL-only) and does not
    # render label_outline_color in ray-traced output.  We therefore ray-trace
    # (1) the scene without labels and (2) the labels alone on white and black
    # backgrounds; the black pass yields an anti-aliased glyph mask, which is dilated
    # by a few pixels and composited as a white halo under the slate glyphs.
    from PIL import Image as PILImage
    from scipy import ndimage as ndi
    lbl_sel = 'pocket and name CA and (resi ' + '+'.join(str(r) for r in key) + ')'
    tmp_scene = os.path.join(OUT2, '_tmp_%s_scene.png' % name)
    tmp_lw = os.path.join(OUT2, '_tmp_%s_lab_white.png' % name)
    tmp_lb = os.path.join(OUT2, '_tmp_%s_lab_black.png' % name)

    cmd.set('ray_opaque_background', 1)
    cmd.hide('labels')
    cmd.ray(2000, 1600)
    cmd.png(tmp_scene, dpi=600)

    cmd.hide('everything')
    cmd.show('labels', lbl_sel)
    cmd.bg_color('white')
    cmd.ray(2000, 1600)
    cmd.png(tmp_lw, dpi=600)
    cmd.bg_color('black')
    cmd.ray(2000, 1600)
    cmd.png(tmp_lb, dpi=600)

    sc = np.asarray(PILImage.open(tmp_scene).convert('RGB'), dtype=np.float32)
    lw = np.asarray(PILImage.open(tmp_lw).convert('RGB'), dtype=np.float32)
    lb = np.asarray(PILImage.open(tmp_lb).convert('RGB'), dtype=np.float32)
    mT = np.clip(lb.max(axis=2) / 255.0, 0.0, 1.0)
    mT[mT < 0.02] = 0.0
    glyph = mT > 0.10
    dist = ndi.distance_transform_edt(~glyph)
    HALO_R, HALO_SOFT = 4.6, 1.5
    halo = np.clip((HALO_R - dist) / HALO_SOFT, 0.0, 1.0)
    out = sc * (1.0 - halo[..., None]) + 255.0 * halo[..., None]
    out = out * (1.0 - mT[..., None]) + lw * mT[..., None]
    outpng = os.path.join(OUT2, name + '_zoom.png')
    PILImage.fromarray(np.clip(out + 0.5, 0, 255).astype(np.uint8)).save(outpng, dpi=(600, 600))
    for f in (tmp_scene, tmp_lw, tmp_lb):
        try:
            os.remove(f)
        except OSError:
            pass
    print('  wrote %s (%.1fs total)' % (outpng, time.time() - t0), flush=True)
    return ok, lines


def render_overlay():
    t0 = time.time()
    cmd.reinitialize()
    define_colors()
    cmd.load(os.path.join(PDB, 'val_ca12_r3_0ns.pdb'), 'ref0')
    cmd.load(os.path.join(PDB, 'val_ca12_r3_79ns.pdb'), 'ref79')
    cmd.remove('resn SOL or resn NA or resn CL')
    cmd.hide('everything')
    cmd.bg_color('white')
    cmd.set('ray_opaque_background', 1)
    cmd.set('ray_shadows', 0)
    cmd.set('antialias', 2)
    cmd.set('ambient', 0.35)
    cmd.set('specular', 0.25)
    cmd.set('cartoon_fancy_helices', 1)
    cmd.set('surface_quality', 1)
    cmd.set('stick_quality', 20)

    cmd.align('ref79 and polymer.protein and name CA', 'ref0 and polymer.protein and name CA')

    cmd.show('cartoon', 'ref0 and polymer.protein')
    cmd.alter('ref0 and polymer.protein', 'b = resv')
    try:
        cmd.spectrum('b', 'firebrick white slate', 'ref0 and polymer.protein')
    except Exception:
        cmd.color('firebrick', 'ref0 and polymer.protein and ss H')
        cmd.color('slate', 'ref0 and polymer.protein and ss S')
        cmd.color('white', 'ref0 and polymer.protein and ss L+""')
    cmd.set('cartoon_transparency', 0.55)
    cmd.show('surface', 'ref0 and polymer.protein')
    cmd.set('surface_color', 'white', 'ref0 and polymer.protein')
    cmd.set('transparency', 0.80)
    cmd.set('transparency_mode', 2)

    cmd.show('sticks', 'ref0 and resn MOL and not elem H')
    cmd.show('sticks', 'ref79 and resn MOL and not elem H')
    cmd.color('slate', 'ref0 and resn MOL')
    cmd.color('gold', 'ref79 and resn MOL')
    cmd.set('stick_radius', 0.22, 'resn MOL and not elem H')

    cmd.show('spheres', 'ref0 and resn ZN')
    cmd.color('steelblue', 'ref0 and resn ZN')
    cmd.set('sphere_scale', 0.42, 'ref0 and resn ZN')
    cmd.distance('coord', 'ref0 and resn ZN', 'ref0 and (polymer.protein or resn MOL) and not name ZN', 2.6, mode=0)
    cmd.color('steelblue', 'coord')
    cmd.set('dash_gap', 0.28)
    cmd.set('dash_length', 0.28)
    cmd.set('dash_radius', 0.07)
    cmd.hide('labels', 'coord')

    key = 'resi 64+94+96+106+119+199'
    cmd.select('keyres', 'ref0 and polymer.protein and (%s)' % key)
    cmd.create('key_obj', 'keyres and not elem H and not (name N+C+O)')
    cmd.hide('everything', 'key_obj')
    cmd.show('sticks', 'key_obj')
    cmd.color('aquamarine', 'key_obj')
    cmd.set('stick_radius', 0.14, 'key_obj')
    cmd.label('keyres and name CA', '"%s%s" % (resn, resi)')
    cmd.label('ref0 and resn ZN', '"Zn2+"')
    cmd.set('label_color', 'steelblue')
    cmd.set('label_size', 20)
    cmd.set('label_font_id', 7)
    cmd.set('label_outline_color', 'white')

    cmd.zoom('ref0 and (resn ZN or resn MOL)', 8)
    cmd.ray(2000, 1600)
    cmd.png(os.path.join(OUT, 'val_ca12_r3_rotation_overlay.png'), dpi=600)
    print('overlay done %.1fs' % (time.time() - t0), flush=True)


def main():
    only = os.environ.get('ONLY')
    if only is None:
        only = 'zoom'
    if only == 'overview':
        for n, l in SYS:
            render_overview(n, l)
    elif only == 'overlay':
        render_overlay()
    elif only == 'zoom':
        for n, l in SYS:
            render_zoom(n, l)
    elif only == 'all':
        for n, l in SYS:
            render_overview(n, l)
        render_overlay()
        for n, l in SYS:
            render_zoom(n, l)
    else:
        for n, l in SYS:
            if n == only:
                render_overview(n, l)
                render_zoom(n, l)
    print('ALL DONE', flush=True)


main()
