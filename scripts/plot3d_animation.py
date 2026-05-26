#!/usr/bin/env python3
"""
Generate 3D animation of the origami crawling robot from simulation output.

Usage:
    python3 scripts/plot3d_animation.py [case_dir] [output_video]

    case_dir:     Path to the simulation case directory (default: ../example)
    output_video: Path to output MP4 file (default: <case_dir>/output/crawl_animation.mp4)

Requirements:
    pip install matplotlib numpy
    ffmpeg must be installed and on PATH
"""

import json
import os
import subprocess
import sys
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from mpl_toolkits.mplot3d.art3d import Poly3DCollection

# ---- Paths ----
if len(sys.argv) >= 2:
    CASE_DIR = sys.argv[1]
else:
    CASE_DIR = os.path.join(os.path.dirname(__file__), '..', 'example')
    CASE_DIR = os.path.abspath(CASE_DIR)

INPUT_JSON = os.path.join(CASE_DIR, "inputdata.json")
OUTPUT_TXT = os.path.join(CASE_DIR, "output", "simDiscretePlate.txt")

if len(sys.argv) >= 3:
    VIDEO_FILE = sys.argv[2]
else:
    VIDEO_FILE = os.path.join(CASE_DIR, "output", "crawl_animation.mp4")

FRAME_DIR = os.path.join(CASE_DIR, "output", "_frames_tmp")

os.makedirs(FRAME_DIR, exist_ok=True)

# ---- Load mesh topology ----
print("Loading mesh topology...")
with open(INPUT_JSON) as f:
    data = json.load(f)

nodes0 = np.array(data["nodes"])
triangles = np.array(data["triangle"])
if triangles.max() >= len(nodes0):
    triangles = triangles - 1

nv = len(nodes0)
nf = len(triangles)

# Build hinge edges (internal edges shared by 2 triangles = fold lines)
edge_to_tris = {}
for fi in range(nf):
    v0, v1, v2 = triangles[fi]
    for edge in [(v0,v1), (v1,v2), (v0,v2)]:
        key = tuple(sorted(edge))
        edge_to_tris.setdefault(key, []).append(fi)

hinge_edges = [edge for edge, tris in edge_to_tris.items() if len(tris) == 2]

# Contact nodes
contacts = data.get("contacts", [])
contact_node_set = set()
for c in contacts:
    for n in c.get("nodes", []):
        contact_node_set.add(n)
contact_list = sorted(contact_node_set)

print(f"Mesh: {nv} nodes, {nf} triangles, {len(hinge_edges)} hinge edges")

# ---- Face colors ----
face_colors = []
for fi in range(nf):
    centroid_z = (nodes0[triangles[fi, 0], 2] + nodes0[triangles[fi, 1], 2] + nodes0[triangles[fi, 2], 2]) / 3
    if centroid_z < 0.1:
        face_colors.append((0.35, 0.65, 0.35, 0.85))   # green bottom
    elif centroid_z > 0.5:
        face_colors.append((0.85, 0.55, 0.25, 0.85))   # warm orange top
    else:
        face_colors.append((0.75, 0.45, 0.35, 0.80))   # brownish sides

# ---- Parse simulation output ----
print("Parsing simulation output...")
all_times = []
all_positions = []

current_positions = None
node_idx = 0
reading_nodes = False
current_time = 0.0

with open(OUTPUT_TXT, 'r') as f:
    for line in f:
        line = line.strip()
        if line.startswith('TIME '):
            if current_positions is not None:
                all_positions.append(current_positions)
                all_times.append(current_time)
            current_time = float(line.split()[1])
            current_positions = np.zeros((nv, 3))
            node_idx = 0
            reading_nodes = False
        elif line == 'NODE':
            reading_nodes = True
            node_idx = 0
        elif reading_nodes and current_positions is not None:
            parts = line.split()
            if len(parts) == 3 and node_idx < nv:
                current_positions[node_idx] = [float(parts[0]), float(parts[1]), float(parts[2])]
                node_idx += 1

if current_positions is not None:
    all_positions.append(current_positions)
    all_times.append(current_time)

all_times = np.array(all_times)
nframes = len(all_positions)
print(f"Parsed {nframes} frames, time range: {all_times[0]:.1f} -> {all_times[-1]:.1f}s")

# ---- Fixed scene bounds (computed across all frames) ----
all_x = np.concatenate([p[:, 0] for p in all_positions])
all_y = np.concatenate([p[:, 1] for p in all_positions])
all_z = np.concatenate([p[:, 2] for p in all_positions])

x_min_scene = all_x.min() - 0.2
x_max_scene = all_x.max() + 0.2
y_min_scene = all_y.min() - 0.3
y_max_scene = all_y.max() + 0.3
z_max_scene = all_z.max() * 1.3

initial_centroid = all_positions[0][contact_list].mean(axis=0)

# Fixed camera
ELEV = 20
AZIM = -105

# ---- Render frames ----
print(f"Rendering {nframes} frames...")

fig = plt.figure(figsize=(16, 9), facecolor='#1a1a2e', dpi=100)
ax = fig.add_subplot(111, projection='3d')
ax.set_facecolor('#1a1a2e')

for frame_num in range(nframes):
    ax.cla()
    pos = all_positions[frame_num]
    t = all_times[frame_num]
    centroid = pos[contact_list].mean(axis=0)
    delta_x = centroid[0] - initial_centroid[0]

    # Triangle mesh
    verts = []
    for fi in range(nf):
        v0, v1, v2 = triangles[fi]
        verts.append([pos[v0], pos[v1], pos[v2]])

    poly = Poly3DCollection(verts, facecolors=face_colors,
                            edgecolors=(0.15, 0.15, 0.15, 0.25), linewidths=0.2)
    ax.add_collection3d(poly)

    # Hinge fold lines
    for (n0, n1) in hinge_edges:
        ax.plot([pos[n0, 0], pos[n1, 0]], [pos[n0, 1], pos[n1, 1]], [pos[n0, 2], pos[n1, 2]],
                color='#442200', linewidth=0.6, alpha=0.4)

    # Ground plane
    gx, gy = np.meshgrid([x_min_scene, x_max_scene], [y_min_scene, y_max_scene])
    gz = np.zeros_like(gx)
    ax.plot_surface(gx, gy, gz, alpha=0.12, color='#445544', zorder=-1)

    # Ground grid for motion reference
    for gx_line in np.arange(np.floor(x_min_scene), np.ceil(x_max_scene), 0.5):
        ax.plot([gx_line, gx_line], [y_min_scene, y_max_scene], [0, 0],
                color='#335533', linewidth=0.3, alpha=0.3)
    for gy_line in np.arange(np.floor(y_min_scene), np.ceil(y_max_scene), 0.5):
        ax.plot([x_min_scene, x_max_scene], [gy_line, gy_line], [0, 0],
                color='#335533', linewidth=0.3, alpha=0.3)

    # Start position marker
    ax.plot([initial_centroid[0], initial_centroid[0]], [y_min_scene, y_max_scene], [0, 0],
            color='#ff6666', linewidth=1.0, alpha=0.4, linestyle='--')
    ax.text(initial_centroid[0], y_max_scene - 0.05, 0.02, 'start',
            color='#ff6666', fontsize=7, alpha=0.6)

    # Contact nodes
    contact_pos = pos[contact_list]
    ax.scatter(contact_pos[:, 0], contact_pos[:, 1], contact_pos[:, 2],
               c='#ff4444', s=6, depthshade=True, zorder=5, alpha=0.7)

    # FIXED axis limits and camera
    ax.set_xlim(x_min_scene, x_max_scene)
    ax.set_ylim(y_min_scene, y_max_scene)
    ax.set_zlim(0, z_max_scene)

    ax.set_xlabel('X', fontsize=8, color='#aaaaaa')
    ax.set_ylabel('Y', fontsize=8, color='#aaaaaa')
    ax.set_zlabel('Z', fontsize=8, color='#aaaaaa')

    ax.set_title(f'Origami Crawl Robot   t = {t:.1f}s   ΔX = {delta_x:.3f}',
                 fontsize=14, fontweight='bold', color='white', pad=5, fontfamily='monospace')

    ax.view_init(elev=ELEV, azim=AZIM)
    ax.set_box_aspect([1.4, 1.0, 0.35])

    ax.tick_params(colors='#888888', labelsize=6)
    ax.xaxis.pane.fill = False
    ax.yaxis.pane.fill = False
    ax.zaxis.pane.fill = False
    ax.xaxis.pane.set_edgecolor('#333333')
    ax.yaxis.pane.set_edgecolor('#333333')
    ax.zaxis.pane.set_edgecolor('#333333')
    ax.grid(True, alpha=0.15, color='#555555')

    frame_path = os.path.join(FRAME_DIR, f"frame_{frame_num:04d}.png")
    fig.savefig(frame_path, dpi=100, facecolor=fig.get_facecolor())

    if frame_num % 10 == 0:
        print(f"  Frame {frame_num}/{nframes}, t={t:.1f}s, ΔX={delta_x:.4f}")

plt.close(fig)

# ---- Combine into video ----
print(f"\nCombining into video...")
cmd = ['ffmpeg', '-y', '-framerate', '15',
       '-i', os.path.join(FRAME_DIR, 'frame_%04d.png'),
       '-c:v', 'libx264', '-pix_fmt', 'yuv420p', '-crf', '18', '-preset', 'medium',
       VIDEO_FILE]
result = subprocess.run(cmd, capture_output=True, text=True)
if result.returncode != 0:
    print("libx264 failed, trying mpeg4...")
    cmd = ['ffmpeg', '-y', '-framerate', '15',
           '-i', os.path.join(FRAME_DIR, 'frame_%04d.png'),
           '-c:v', 'mpeg4', '-q:v', '3', VIDEO_FILE]
    subprocess.run(cmd, capture_output=True, text=True)

if os.path.exists(VIDEO_FILE):
    vsize = os.path.getsize(VIDEO_FILE)
    print(f"\nVideo saved: {VIDEO_FILE}")
    print(f"  Size: {vsize/1024/1024:.1f} MB, Duration: {nframes/15:.1f}s at 15fps")
else:
    print("Video generation failed!")

subprocess.run(['rm', '-rf', FRAME_DIR])
print("Done!")
