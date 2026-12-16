#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Zb040 · 质量三圆：绕弦环绕镜头（5 s / 24 fps / 1280×720）。

读取 ZeroGPU/results/zb040_mass_circle.blend（由 zb040_mass_circle_scene.py 生成），
把 HeroCam 绕弦（z 轴）从方位角 30° 平滑转到 150°，逐帧渲染 PNG 到
ZeroGPU/results/zb040_anim_frames/。

用法：
  blender -b -P ZeroGPU/src/zb040_mass_circle_anim.py
"""
import math
import sys
from pathlib import Path

import bpy
from mathutils import Vector

ROOT = Path("/Users/oygb/Downloads/Zero")
RESULTS = ROOT / "ZeroGPU" / "results"
BLEND = RESULTS / "zb040_mass_circle.blend"
FRAMES = RESULTS / "zb040_anim_frames"

FPS = 24
N_FRAMES = 120           # 5 s
RES = (1280, 720)
SAMPLES = 16


def main():
    bpy.ops.wm.open_mainfile(filepath=str(BLEND))
    sc = bpy.context.scene
    cam = bpy.data.objects["HeroCam"]
    # 清掉旧动画数据（若有）
    cam.animation_data_clear()
    tgt = Vector((0.9, 0.0, -0.35))
    d = 19.5
    el = math.radians(15.0)
    a0, a1 = math.radians(30.0), math.radians(150.0)

    def ease(t):
        return t * t * (3 - 2 * t)

    for i in range(N_FRAMES):
        f = i + 1
        t = ease(i / (N_FRAMES - 1))
        az = a0 + (a1 - a0) * t
        loc = tgt + Vector((d * math.cos(el) * math.cos(az),
                            d * math.cos(el) * math.sin(az),
                            d * math.sin(el)))
        cam.location = loc
        cam.rotation_euler = (tgt - loc).to_track_quat("-Z", "Y").to_euler()
        cam.keyframe_insert("location", frame=f)
        cam.keyframe_insert("rotation_euler", frame=f)
    # 线性插值（每帧都有键，关键是避免额外回冲）
    ad = cam.animation_data
    if ad and ad.action:
        for fc in ad.action.fcurves:
            for kp in fc.keyframe_points:
                kp.interpolation = "LINEAR"

    sc.render.fps = FPS
    sc.frame_start, sc.frame_end = 1, N_FRAMES
    sc.render.resolution_x, sc.render.resolution_y = RES
    sc.render.resolution_percentage = 100
    sc.render.image_settings.file_format = "PNG"
    sc.render.filepath = str(FRAMES / "f_")
    sc.eevee.taa_render_samples = SAMPLES
    FRAMES.mkdir(parents=True, exist_ok=True)
    print("RENDER ANIM:", N_FRAMES, "frames ->", FRAMES)
    bpy.ops.render.render(animation=True)
    print("ANIM DONE")


if __name__ == "__main__":
    main()
