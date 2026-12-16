#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Zb040 · 质量三圆的三维 Blender 场景（Blender 4.5 LTS，EEVEE-Next）。

前置： python3 ZeroGPU/src/zb040_mass_circle_3d.py  → ZeroGPU/results/zb040_mass_circle_3d.json

用法：
  blender -b -P ZeroGPU/src/zb040_mass_circle_scene.py -- [--az 角度] [--el 角度] [--dist 距离]
          [--lens 焦距] [--res WxH] [--out 路径] [--blend 路径] [--samples N]

场景内容（全部来自 JSON，绝不手写几何）：
  · 一条公共弦（z 轴，±c 之间）＋两个金色零点（γ / g）＋紫色中微子光晕（ν 贴零点）
  · 三个过弦的圆：R_k = c·sec θ_k*，平面绕弦 120°；三色区分三代
  · 12 个质量 → 每层 3 代，每个质量值 4 个落点（远侧 ±z 粒子、近侧 ±z 反粒子）
      - 粒子：实心发光珠；反粒子：同色圆环（空心）
      - 夸克：三珠 / 三环（×3 色重数）
      - 中微子：贴零点（HUD 说明；不画 10⁻⁵ 的点）
  · 星空背景（浅景深/景深不做，保持干净）
"""
import json
import math
import os
import sys
from pathlib import Path

import bpy
import mathutils
from mathutils import Vector

ROOT = Path("/Users/oygb/Downloads/Zero")
RESULTS = ROOT / "ZeroGPU" / "results"
GEOM_JSON = RESULTS / "zb040_mass_circle_3d.json"
DEFAULT_BLEND = RESULTS / "zb040_mass_circle.blend"

# ── 解析命令行 ───────────────────────────────────────────────────────
def parse_args():
    argv = sys.argv
    argv = argv[argv.index("--") + 1:] if "--" in argv else []
    opt = {
        "az": 30.0, "el": 15.0, "dist": 19.5, "lens": 42.0,
        "res": "2560x1440", "out": str(RESULTS / "zb040_mass_circle_hero_raw.png"),
        "blend": str(DEFAULT_BLEND), "samples": 48, "target": "0.9,0.0,-0.35",
        "save": "1", "cam_name": "HeroCam", "view": "Standard",
        "look": "None", "emat": "1.0",
        "focus": "0", "panel": "0", "proj": "", "mscale": "0", "hand": "L",
    }
    i = 0
    while i < len(argv):
        k = argv[i].lstrip("-")
        if k in opt and i + 1 < len(argv):
            opt[k] = argv[i + 1]
            i += 2
        else:
            i += 1
    opt["az"] = float(opt["az"]); opt["el"] = float(opt["el"])
    opt["dist"] = float(opt["dist"]); opt["lens"] = float(opt["lens"])
    opt["samples"] = int(opt["samples"])
    opt["emat"] = float(opt["emat"])
    opt["focus"] = int(opt["focus"]); opt["panel"] = int(opt["panel"])
    opt["mscale"] = float(opt["mscale"])
    if opt["mscale"] <= 0:
        opt["mscale"] = {0: 1.0, 1: 0.32, 2: 0.62, 3: 1.0}.get(opt["panel"], 1.0)
    if not opt["proj"]:
        tag = ("panel%d_%s" % (int(opt["panel"]), opt["hand"])) if int(opt["panel"]) else opt["cam_name"].lower()
        opt["proj"] = str(RESULTS / f"zb040_proj_{tag}.json")
    opt["target"] = [float(x) for x in str(opt["target"]).split(",")]
    w, h = str(opt["res"]).lower().split("x")
    opt["res"] = (int(w), int(h))
    return opt


OPT = parse_args()
G = json.loads(GEOM_JSON.read_text(encoding="utf-8"))
C = G["c"]
STATES = G["states"]
CIRCLES = G["circles"]
PHI = G["phi_deg"]

def S(x):
    return x * OPT["mscale"]


GEN_RGB = {
    1: (0.05, 0.30, 1.00),   # 第 1 代：蓝
    2: (0.55, 0.08, 1.00),   # 第 2 代：紫
    3: (0.00, 0.70, 0.50),   # 第 3 代：青绿
}
LAYER_RGB = {
    "nu": (0.62, 0.15, 1.00),
    "e":  (0.20, 0.55, 1.00),
    "u":  (1.00, 0.22, 0.05),
    "d":  (0.08, 0.80, 0.20),
}


# ── 基础工具 ─────────────────────────────────────────────────────────
def emit_mat(name, color, strength, alpha=1.0):
    m = bpy.data.materials.new(name)
    m.use_nodes = True
    nt = m.node_tree
    nt.nodes.clear()
    out = nt.nodes.new("ShaderNodeOutputMaterial")
    em = nt.nodes.new("ShaderNodeEmission")
    em.inputs["Color"].default_value = (*color, 1.0)
    em.inputs["Strength"].default_value = strength
    if alpha < 1.0:
        m.blend_method = "BLEND"
        m.show_transparent_back = True
        tr = nt.nodes.new("ShaderNodeBsdfTransparent")
        mix = nt.nodes.new("ShaderNodeMixShader")
        mix.inputs[0].default_value = alpha
        nt.links.new(tr.outputs["BSDF"], mix.inputs[1])
        nt.links.new(em.outputs["Emission"], mix.inputs[2])
        nt.links.new(mix.outputs["Shader"], out.inputs["Surface"])
    else:
        nt.links.new(em.outputs["Emission"], out.inputs["Surface"])
    return m


def bead_mat(name, color, strength=2.2):
    """珠体：亮芯（白） + 饱和色外壳的发光材质（Fresnel 混合）。"""
    m = bpy.data.materials.new(name)
    m.use_nodes = True
    nt = m.node_tree
    nt.nodes.clear()
    out = nt.nodes.new("ShaderNodeOutputMaterial")
    em = nt.nodes.new("ShaderNodeEmission")
    em.inputs["Strength"].default_value = strength
    lw = nt.nodes.new("ShaderNodeLayerWeight")
    lw.inputs["Blend"].default_value = 0.42
    ramp = nt.nodes.new("ShaderNodeMixRGB")
    ramp.blend_type = "MIX"
    ramp.inputs["Fac"].default_value = 0.0
    nt.links.new(lw.outputs["Facing"], ramp.inputs["Fac"])
    ramp.inputs["Color1"].default_value = (*[min(1.0, c) for c in color], 1.0)
    ramp.inputs["Color2"].default_value = (*[min(1.0, c * 0.85) for c in color], 1.0)
    nt.links.new(ramp.outputs["Color"], em.inputs["Color"])
    nt.links.new(em.outputs["Emission"], out.inputs["Surface"])
    return m


def link(ob):
    bpy.context.collection.objects.link(ob)
    return ob


def add_curve(name, pts, radius, mat, cyclic=False):
    cu = bpy.data.curves.new(name, "CURVE")
    cu.dimensions = "3D"
    cu.bevel_depth = radius
    cu.bevel_resolution = 3
    cu.use_fill_caps = True
    sp = cu.splines.new("POLY")
    sp.points.add(len(pts) - 1)
    for i, p in enumerate(pts):
        sp.points[i].co = (p[0], p[1], p[2], 1.0)
    sp.use_cyclic_u = cyclic
    ob = bpy.data.objects.new(name, cu)
    link(ob)
    ob.data.materials.append(mat)
    ob.visible_shadow = False
    return ob


def circle_points(gen, n=360):
    c = CIRCLES[gen]
    R, D = c["R"], c["D"]
    a = math.radians(PHI[gen])
    ux, uy = math.cos(a), math.sin(a)
    pts = []
    for k in range(n):
        psi = 2 * math.pi * k / n
        x = D + R * math.cos(psi)
        z = R * math.sin(psi)
        pts.append((x * ux, x * uy, z))
    return pts


def triad_offsets(gen):
    a = math.radians(PHI[gen])
    u = Vector((math.cos(a), math.sin(a), 0.0))
    z = Vector((0.0, 0.0, 1.0))
    r = S(0.055)
    return [r * (math.cos(t) * u + math.sin(t) * z) for t in (math.radians(90), math.radians(210), math.radians(330))]


def strength_for_gen(gen, base):
    """focus != 0 时，非 focus 代的物件压暗。"""
    if OPT["focus"] and gen + 1 != OPT["focus"]:
        return base * 0.10
    return base


NU_DSHOW = 0.060


def nu_display_positions():
    """中微子贴零点的放大示意位置：按 Zb040 推论 4.3 给 4 个位置（粒子/反粒子 × L/R）。
    far: x=+d, z=±sqrt(c²+2Dd−d²)；near: x=−d, z=±sqrt(c²−2Dd−d²)。"""
    out = []
    for st in STATES:
        if st["layer"] != "nu":
            continue
        gen = st["gen"] - 1
        Dk = CIRCLES[gen]["D"]
        a = math.radians(PHI[gen])
        u = (math.cos(a), math.sin(a), 0.0)
        d = NU_DSHOW
        zf = math.sqrt(max(0.0, C * C + 2 * Dk * d - d * d))
        zn = math.sqrt(max(0.0, C * C - 2 * Dk * d - d * d))
        for kind, hand, x, z in (
            ("particle", "L", +d, +zf),
            ("particle", "R", +d, -zf),
            ("antiparticle", "L", -d, +zn),
            ("antiparticle", "R", -d, -zn),
        ):
            out.append({"gen": st["gen"], "layer": "nu", "kind": kind, "hand": hand,
                        "xyz": (x * u[0], x * u[1], z)})
    return out


def make_octahedron(name, loc, r, mat):
    """R 手粒子的菱珠（八面体，平直棱面）。"""
    verts = [(r, 0, 0), (-r, 0, 0), (0, r, 0), (0, -r, 0), (0, 0, r), (0, 0, -r)]
    faces = [(0, 2, 4), (2, 1, 4), (1, 3, 4), (3, 0, 4),
             (2, 0, 5), (1, 2, 5), (3, 1, 5), (0, 3, 5)]
    me = bpy.data.meshes.new(name)
    me.from_pydata(verts, [], faces)
    me.update()
    ob = bpy.data.objects.new(name, me)
    link(ob)
    ob.location = loc
    ob.data.materials.append(mat)
    ob.visible_shadow = False
    return ob


def make_ring(name, loc, major, minor, major_segments, mat, rot):
    bpy.ops.mesh.primitive_torus_add(location=loc, major_radius=major, minor_radius=minor,
                                     major_segments=major_segments, minor_segments=8 if major_segments < 10 else 10,
                                     rotation=rot)
    ob = bpy.context.object
    ob.name = name
    ob.data.materials.append(mat)
    ob.visible_shadow = False
    return ob


def make_particle_solid(name, loc, hand, radius_L, radius_R, mat):
    # 粒子一律圆珠；R 手由调用方另加细圆环（带环珠）
    bpy.ops.mesh.primitive_uv_sphere_add(segments=28, ring_count=14, radius=radius_L, location=loc)
    ob = bpy.context.object
    ob.name = name
    ob.data.materials.append(mat)
    ob.visible_shadow = False
    return ob


def add_halo(name, loc, major, minor, mat, a):
    return make_ring(name, loc, major, minor, 40, mat, (math.pi / 2, 0, a + math.pi))


def add_anti_rings(prefix, loc, hand, major_L, minor_L, major_in, major_out, minor_R, mat, a, segs):
    rot = (math.pi / 2, 0, a + math.pi)
    if hand == "L":
        return [make_ring(prefix + "_L", loc, major_L, minor_L, segs, mat, rot)]
    return [
        make_ring(prefix + "_Ri", loc, major_in, minor_R, segs, mat, rot),
        make_ring(prefix + "_Ro", loc, major_out, minor_R, segs, mat, rot),
    ]


# ── 场景 ─────────────────────────────────────────────────────────────
def reset_scene():
    bpy.ops.wm.read_factory_settings(use_empty=True)
    for coll in (bpy.data.images, bpy.data.materials, bpy.data.meshes, bpy.data.curves, bpy.data.lights):
        for blk in list(coll):
            try:
                coll.remove(blk)
            except Exception:
                pass
    sc = bpy.context.scene
    sc.render.fps = 24
    sc.render.resolution_x, sc.render.resolution_y = OPT["res"]
    sc.render.resolution_percentage = 100
    sc.render.engine = "BLENDER_EEVEE_NEXT"
    sc.eevee.taa_render_samples = OPT["samples"]
    sc.view_settings.view_transform = OPT["view"]
    try:
        sc.view_settings.look = OPT["look"]
    except Exception as e:
        print("LOOK fallback:", e)
    sc.render.use_compositing = True
    sc.render.use_sequencer = False
    sc.render.film_transparent = False
    return sc


def build_world(sc):
    w = bpy.data.worlds.new("Space")
    w.use_nodes = True
    nt = w.node_tree
    bg = nt.nodes["Background"]
    bg.inputs["Color"].default_value = (0.0015, 0.003, 0.010, 1.0)
    bg.inputs["Strength"].default_value = 1.0
    sc.world = w


def build_stars():
    import random
    random.seed(40120)
    mat = emit_mat("StarsM", (0.72, 0.82, 1.0), 1.6)
    for i in range(260):
        u, v = random.random(), random.random()
        th, ph = 2 * math.pi * u, math.acos(2 * v - 1)
        r = random.choice([34, 38, 42, 48])
        rad = random.uniform(0.025, 0.085)
        bpy.ops.mesh.primitive_ico_sphere_add(subdivisions=1, radius=rad,
                                              location=(r * math.sin(ph) * math.cos(th),
                                                        r * math.sin(ph) * math.sin(th),
                                                        r * math.cos(ph)))
        ob = bpy.context.object
        ob.name = f"Star{i}"
        ob.data.materials.append(mat)
        ob.visible_shadow = False


def build_geometry():
    # 弦
    chord_mat = emit_mat("ChordM", (1.00, 0.86, 0.62), 1.15 * OPT["emat"])
    add_curve("公共弦", [(0, 0, -C), (0, 0, C)], S(0.015), chord_mat)

    # 三圆
    for k in range(3):
        pts = circle_points(k)
        mat = emit_mat(f"Circle{k+1}M", GEN_RGB[k + 1],
                       strength_for_gen(k, 1.05 * OPT["emat"]))
        add_curve(f"圆{k+1}", pts, S(0.013), mat, cyclic=True)

    # 零点 + 中微子光晕
    zero_mat = emit_mat("ZeroM", (1.00, 0.72, 0.30), 2.3 * OPT["emat"])
    nu_ring_mat = emit_mat("NuHaloM", (0.62, 0.15, 1.00), 1.0 * OPT["emat"])
    for z in (+C, -C):
        bpy.ops.mesh.primitive_uv_sphere_add(segments=32, ring_count=16, radius=S(0.046),
                                             location=(0, 0, z))
        ob = bpy.context.object
        ob.name = "零点_" + ("Y" if z > 0 else "g")
        ob.data.materials.append(zero_mat)
        ob.visible_shadow = False

    # 中微子：贴零点的放大示意（±z 两位 × 粒子/反粒子；L=圆珠/圆环，R=带环珠/双环）
    nu_rgb = (0.62, 0.15, 1.00)
    for rec in nu_display_positions():
        gen = rec["gen"] - 1
        if OPT["focus"] and rec["gen"] != OPT["focus"]:
            continue
        pos = rec["xyz"]
        anti = rec["kind"] == "antiparticle"
        col = tuple(c * 0.55 for c in nu_rgb) if anti else nu_rgb
        mat = bead_mat(f"NuShowM_{rec['gen']}_{rec['kind']}_{rec['hand']}",
                       col, strength_for_gen(gen, (0.9 if anti else 1.05) * OPT["emat"]))
        nm = f"NuShow_{rec['gen']}_{rec['kind']}_{rec['hand']}"
        make_particle_solid(nm, pos, rec["hand"], S(0.034), S(0.034), mat)
    # 轻子 / 夸克落点
    for st in STATES:
        if st["mass_MeV"] == 0.0 or st["layer"] == "nu":
            continue
        if OPT["focus"] and st["gen"] != OPT["focus"]:
            continue
        layer = st["layer"]
        rgb = LAYER_RGB[layer]
        mult = st["multiplicity"]
        gen = st["gen"] - 1
        a = math.radians(PHI[gen])
        normal = (-math.sin(a), math.cos(a), 0.0)
        for pos_key, rec in st["positions"].items():
            if rec["xyz"] is None or not rec.get("exists", True):
                continue
            p = Vector(rec["xyz"])
            is_particle = rec["kind"] == "particle"
            hand = rec["hand"]
            if mult == 1:
                if is_particle:
                    mat = bead_mat("BM_" + st["symbol"] + "_" + pos_key, rgb,
                                   strength_for_gen(gen, 1.05 * OPT["emat"]))
                else:
                    dim = tuple(c * 0.55 for c in rgb)
                    mat = bead_mat("AM_" + st["anti_symbol"] + "_" + pos_key, dim,
                                   strength_for_gen(gen, 0.90 * OPT["emat"]))
                ob = make_particle_solid(f"{'P' if is_particle else 'A'}_{st['symbol']}_{pos_key}",
                                         p, hand, S(0.068), S(0.068), mat)
            else:
                offs = triad_offsets(gen)
                for j, off in enumerate(offs):
                    q = p + off
                    if is_particle:
                        mat = bead_mat("BM_" + st["symbol"] + "_" + pos_key + f"_{j}", rgb,
                                       strength_for_gen(gen, 1.05 * OPT["emat"]))
                    else:
                        dim = tuple(c * 0.55 for c in rgb)
                        mat = bead_mat("AM_" + st["anti_symbol"] + "_" + pos_key + f"_{j}", dim,
                                       strength_for_gen(gen, 0.90 * OPT["emat"]))
                    ob = make_particle_solid(f"{'P' if is_particle else 'A'}_{st['symbol']}_{pos_key}_{j}",
                                             q, hand, S(0.036), S(0.036), mat)

    # 灯光：只给珠体一点高光
    for nm, loc, energy, size in (
        ("Key", (4.0, -7.0, 6.0), 900.0, 5.0),
        ("Rim", (-6.0, 5.0, -4.0), 600.0, 6.0),
    ):
        ld = bpy.data.lights.new(nm, "AREA")
        ld.energy = energy
        ld.size = size
        ob = bpy.data.objects.new(nm, ld)
        link(ob)
        ob.location = loc
        direction = Vector((1.2, 0.0, 0.0)) - Vector(loc)
        ob.rotation_euler = direction.to_track_quat("-Z", "Y").to_euler()


PANEL_WINDOWS = {
    1: {"center": (0.0, 2.00), "width": 0.72},
    2: {"center": (0.0, 1.95), "width": 2.00},
    3: {"center": (0.10, 1.45), "width": 4.60},
}


def build_camera(sc):
    cd = bpy.data.cameras.new(OPT["cam_name"])
    cd.lens = OPT["lens"]
    cd.clip_start = 0.05
    cd.clip_end = 500
    cam = bpy.data.objects.new(OPT["cam_name"], cd)
    link(cam)
    sc.camera = cam
    if OPT["panel"] in PANEL_WINDOWS:
        k = OPT["panel"] - 1
        win = PANEL_WINDOWS[OPT["panel"]]
        a = math.radians(PHI[k])
        u = Vector((math.cos(a), math.sin(a), 0.0))
        zhat = Vector((0.0, 0.0, 1.0))
        n = Vector((-math.sin(a), math.cos(a), 0.0))
        zc = win["center"][1] if OPT["hand"] == "L" else -win["center"][1]
        tgt = u * win["center"][0] + zhat * zc
        cd.type = "ORTHO"
        cd.ortho_scale = win["width"]
        w, h = OPT["res"]
        cd.sensor_fit = "HORIZONTAL"
        cam.matrix_world = mathutils.Matrix((
            (u.x, zhat.x, -n.x, tgt.x - 10.0 * n.x),
            (u.y, zhat.y, -n.y, tgt.y - 10.0 * n.y),
            (u.z, zhat.z, -n.z, tgt.z - 10.0 * n.z),
            (0.0, 0.0, 0.0, 1.0),
        ))
        return cam
    az, el = math.radians(OPT["az"]), math.radians(OPT["el"])
    tgt = Vector(OPT["target"])
    d = OPT["dist"]
    cam.location = tgt + Vector((d * math.cos(el) * math.cos(az),
                                 d * math.cos(el) * math.sin(az),
                                 d * math.sin(el)))
    cam.rotation_euler = (tgt - cam.location).to_track_quat("-Z", "Y").to_euler()
    return cam


def setup_compositor(sc):
    sc.use_nodes = True
    nt = sc.node_tree
    nt.nodes.clear()
    rl = nt.nodes.new("CompositorNodeRLayers")
    gl = nt.nodes.new("CompositorNodeGlare")
    gl.glare_type = "FOG_GLOW"
    gl.quality = "HIGH"
    gl.threshold = 0.55
    gl.size = 8
    gl.mix = -0.65
    comp = nt.nodes.new("CompositorNodeComposite")
    nt.links.new(rl.outputs["Image"], gl.inputs["Image"])
    nt.links.new(gl.outputs["Image"], comp.inputs["Image"])


def project_bounds(sc, cam):
    from bpy_extras.object_utils import world_to_camera_view
    pts = []
    for k, c in enumerate(CIRCLES):
        R, D = c["R"], c["D"]
        a = math.radians(PHI[k])
        for i in range(73):
            psi = 2 * math.pi * i / 72
            x = D + R * math.cos(psi)
            z = R * math.sin(psi)
            pts.append(Vector((x * math.cos(a), x * math.sin(a), z)))
    for z in (+C, -C):
        pts.append(Vector((0, 0, z)))
    xs, ys = [], []
    for p in pts:
        co = world_to_camera_view(sc, cam, p)
        xs.append(co.x); ys.append(co.y)
    return min(xs), max(xs), min(ys), max(ys)


def export_projection(sc, cam):
    from bpy_extras.object_utils import world_to_camera_view
    out = {"res": list(OPT["res"]), "panel": OPT["panel"], "focus": OPT["focus"],
           "hand": OPT["hand"], "states": [], "points": {}, "nu_display": []}
    for st in STATES:
        rec = {"layer": st["layer"], "gen": st["gen"], "symbol": st["symbol"],
               "anti_symbol": st["anti_symbol"], "mass_text": st["mass_text"],
               "mass_MeV": st["mass_MeV"], "d": st["d"], "d_over_cap": st["d_over_cap"],
               "positions": {}}
        for pk, pr in st["positions"].items():
            if pr.get("xyz") is None:
                continue
            co = world_to_camera_view(sc, cam, Vector(pr["xyz"]))
            rec["positions"][pk] = {"x": co.x, "y": co.y, "z": co.z,
                                    "kind": pr["kind"], "hand": pr["hand"],
                                    "exists": pr.get("exists", True)}
        out["states"].append(rec)
    for rec in nu_display_positions():
        co = world_to_camera_view(sc, cam, Vector(rec["xyz"]))
        out["nu_display"].append({"gen": rec["gen"], "kind": rec["kind"], "hand": rec["hand"],
                                  "x": co.x, "y": co.y, "z": co.z})
    for nm, p in (("zero_top", (0, 0, C)), ("zero_bot", (0, 0, -C)), ("chord_mid", (0, 0, 0))):
        co = world_to_camera_view(sc, cam, Vector(p))
        out["points"][nm] = {"x": co.x, "y": co.y, "z": co.z}
    for k in range(3):
        c = CIRCLES[k]
        a = math.radians(PHI[k])
        u = Vector((math.cos(a), math.sin(a), 0.0))
        p = u * (c["D"] + c["R"])   # ψ=0 远点（离弦最远）
        co = world_to_camera_view(sc, cam, p)
        out["points"][f"circle{k+1}_far"] = {"x": co.x, "y": co.y, "z": co.z}
        p2 = u * c["D"] + Vector((0, 0, c["R"]))  # ψ=90° 圆顶
        co2 = world_to_camera_view(sc, cam, p2)
        out["points"][f"circle{k+1}_top"] = {"x": co2.x, "y": co2.y, "z": co2.z}
        for deg in range(0, 360, 30):
            psi = math.radians(deg)
            x = c["D"] + c["R"] * math.cos(psi)
            z = c["R"] * math.sin(psi)
            pp = u * x + Vector((0, 0, z))
            co3 = world_to_camera_view(sc, cam, pp)
            out["points"][f"circle{k+1}_psi{deg:03d}"] = {"x": co3.x, "y": co3.y, "z": co3.z}
    if OPT["proj"]:
        Path(OPT["proj"]).write_text(json.dumps(out, ensure_ascii=False, indent=2), encoding="utf-8")
        print("PROJ", OPT["proj"])


def main():
    sc = reset_scene()
    build_world(sc)
    if OPT["panel"] == 0:
        build_stars()
    build_geometry()
    cam = build_camera(sc)
    setup_compositor(sc)
    sc.frame_set(1)
    bpy.context.view_layer.update()
    b = project_bounds(sc, cam)
    print("SCREEN BOUNDS x[%.3f, %.3f] y[%.3f, %.3f]" % b)
    export_projection(sc, cam)
    if OPT["save"] == "1":
        Path(OPT["blend"]).parent.mkdir(parents=True, exist_ok=True)
        bpy.ops.wm.save_as_mainfile(filepath=OPT["blend"])
        print("SAVED", OPT["blend"])
    sc.render.filepath = OPT["out"]
    Path(OPT["out"]).parent.mkdir(parents=True, exist_ok=True)
    bpy.ops.render.render(write_still=True)
    print("RENDERED", OPT["out"])


if __name__ == "__main__":
    main()
