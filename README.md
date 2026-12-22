# View–Transport Factorization (VTF)

A theory and a working CPU prototype for rendering that moves light transport out of the view loop.

The idea: light transport does not depend on the camera. Bake the scene once into a flat **transport field** of surfels. Then render any camera angle by scanning, sorting and blending that field. In the pure view stage there is no secondary ray tracing, no tree traversal and no Monte Carlo noise.

The pure scan–sort–blend view stage is used by the cake test in `vtf.cpp`. The other validation views are hybrids: the Cornell room view casts one primary visibility ray per 4x4 subpixel and gathers baked surfels on the hit triangle; the donut and mirror/glass prototypes cast one primary visibility ray per sample through a BVH and read surfels by grid lookup, and the mirror/glass one also casts exact specular rays.

Read the full paper: [THEORY.md](THEORY.md).

## Status: research prototype

This repository is a research prototype that tests one idea with concrete scenes and measurements. It is not a renderer product, a general renderer or a model viewer.

- Each test scene is fixed in code: geometry, scale, materials, lights and camera are set per scene. The donut test always opens `donut_scene.obj` and `donut_diff.ppm`, and its scale, material and UV scale are hard-coded.
- The loaders are minimal: OBJ and binary PPM for the donut test, its own scene format for the Cornell room and gallery. There is no glb, gltf, fbx or PNG/JPG loader, no scene file to point at another model, and no UI. The cake source model under `models/cake/` is a glTF file, and only Blender reads it in `cake_scene.py` to make `cake.obj` and the PPM texture.
- Materials are diffuse. `vtf_ext.cpp` adds mirror and glass as exact view-time rays. There is no rough metal, no normal map, no depth of field, no motion blur and no changing geometry.
- Converting another model means exporting it from Blender to OBJ plus a PPM texture, then writing a scene builder for it.
- All numbers in this README are from measurements on a 2-vCPU machine. Reference images are Blender renders or the repo's own path tracer of the same scene; they are not ground truth.

What is proven and what is not is listed in [THEORY.md](THEORY.md) section 7 and [REPORT.md](REPORT.md).

## Results at a glance

| test | result |
|---|---|
| Diffuse Cornell room, 150k surfels, 200x150 (current code) | bake 55.7 s; hybrid view 215.8 ms (main) and 217.3 ms (second camera); about 17x faster per view at matched error away from the emitter edge (main camera), about 14x on its full image, and about 29x on the second camera full image (estimated) vs a CPU path tracer |
| Textured cake, 1.8M surfels, 1920x1080 | bake 233.0 s; view 3.20 s (2x2 supersampled); PSNR 28.20 dB vs Blender Cycles (192 spp) |
| Convergence law | max error stays under Λ·r at every density on a smooth analytic field |
| View scaling | keys and sort linear in surfel count S, independent of pixel count P; no log N term measured |
| Donut turntable, 1080p, 120 frames | Blender 4.2.9 Cycles with adaptive sampling and denoiser: 5719 s total (47.7 s/frame); VTF: one 216 s bake + about 1284 s for all 120 frames (10.7 s/frame); mean PSNR 34.27 dB vs Blender (min 33.38, max 36.50) |

What is not proven: the view stage is not shown to be bandwidth-bound; the field is larger than a BVH (48 bytes per surfel); the baked field holds diffuse radiance only (mirror and glass are exact view-time rays in `vtf_ext.cpp`, not baked); and the Cornell, donut and mirror/glass renderers are hybrids with primary rays. See [THEORY.md](THEORY.md) section 7 and [REPORT.md](REPORT.md).

## Build

Single C++17 file, no dependencies:

```bash
g++ -O3 -march=native -std=c++17 -o vtf vtf.cpp
```

## Usage

Run from the repository root.

```bash
# convergence law on an analytic field
./vtf errorlaw

# view-stage scaling with surfel count and pixel count
# (bake writes a field file; scale renders it and prints the pass timings)
./vtf bake field_100000.bin 100000 64
./vtf scale field_100000.bin 100000 320 240
./vtf scale field_100000.bin 100000 640 480

# diffuse Cornell room with an occluding box
./vtf cornell 150000 256 200 150

# textured cake: S surfels, bake samples, width, height, optional own path tracer spp
# set VTF_SS for supersampling (default 2)
VTF_SS=2 ./vtf cake 1800000 72 1920 1080
VTF_SS=2 ./vtf cake 400000 64 640 480 32

# re-render the main camera from the saved field without a re-bake
VTF_SS=2 ./vtf cakemain 1920 1080

# render 10 camera angles from the saved field cakerun/cake_field.bin (no re-bake)
./vtf cakeviews 640 480
```

`cornell` and `cake` write PPM images and a binary field under `cakerun/` or the working directory. `cakeviews` loads `cakerun/cake_field.bin` and writes `cakerun/angles/angle_01.ppm` to `angle_10.ppm`.


## Donut turntable, 1080p, 120 frames (Blender vs VTF)

An honest, best-effort comparison on a scene where Blender is strong: a static donut, plate and table with an orbiting camera and three area lights that animate colour and strength. Both renderers get the same scene description and the same 120 frames.

Settings, set to be good for each renderer:

| | Blender | VTF |
|---|---|---|
| engine | Blender 4.2.9 Cycles, CPU, 2 threads | own C++ gather renderer, 2 threads |
| quality | 32 samples max, adaptive sampling (threshold 0.02, min 16), OpenImageDenoise, up to 12 bounces (4 diffuse, 4 glossy, 4 transmission) | 2,000,000 surfels baked once (48 direct + 24 indirect samples each, 216.21 s), 8x8 jittered supersampling on edge pixels only, adaptive gather kernel 1.4 to 2.0 x surfel radius (wider on the flat plate and table) |
| light animation | colour and energy per frame, exact | per-frame multipliers on the baked light basis |
| frame time | 47.7 s average (45.6 to 54.3 s) | 10.7 s average |
| 120 frame total | 5719 s (95 min) | about 1284 s (21 min), plus the 216 s bake = 1500 s (25 min) |

The VTF bake is paid once and reused for all 120 camera angles and light states. Adding new frames from the same bake costs only the 10.7 s per frame.

Result: mean PSNR 34.27 dB against the Blender frames (min 33.38 on frame 52, max 36.50). VTF takes about 1/3.8 of Blender's total time on this 2-vCPU machine. PSNR only says how close VTF is to this Blender render. It does not say which image is closer to the real scene.

What the close look shows:
- Smoothness and soft shadows match closely. The plate and table are smooth, the cast shadows have the same softness and shape, and the donut and sprinkles match.
- Edges: the donut and plate silhouettes are anti-aliased with 8x8 jittered supersampling on the pixels that actually cross a part boundary, depth jump, normal change or lighting jump. The plate's outer rim band and its soft shadow line are still slightly more mottled than Blender's clean denoised edge.
- VTF's plate is a little brighter and warmer than Blender's (mean RGB 255, 244, 206 vs 255, 232, 196 at frame 0). Our own 64-sample path tracer agrees more with the VTF value there, so this is a tone difference between the two renderers, not a VTF error.
- Blender's output is clean (the denoiser removes grain). VTF shows very fine grain on close inspection but no black specks in all 120 frames.
- VTF is diffuse-only here. Blender's full material, bounce and denoiser stack is used, and the scene has no glossy part that would favour Blender more.

Files in `donut-video-1080p/`:
- `blender_1080p.mp4`, `vtf_1080p.mp4`: full 120 frame videos, 1920x1080, 24 fps.
- `compare_1080p.mp4`: Blender left, VTF right, 960x540 each.
- `contact_sheet_1080p.png`: frames 0, 30, 60 and 90, Blender top row, VTF bottom row.
- `frame000_side_by_side_1080p.png`, `rim_crop_1080p_1to1.png`, `rim_crop_1080p_2x.png`, `shadow_crop_f060_1to1.png`: stills and native-pixel crops.
- `metrics_1080p.json`, `per_frame_metrics_1080p.csv`: settings, times and per-frame PSNR.
- `blender_donut_1080.py`, `vtf_donut_1080.cpp`: the exact source used for both renders.

Known limits: static geometry only, diffuse surfaces only, three fixed light positions (brightness and colour may change), up to two indirect diffuse bounces in the bake (path depth 3), no depth of field, no motion blur, no environment light. The view stage casts one primary visibility ray per sample and reads surfels by grid lookup, so this renderer is a hybrid, not the pure scan–sort–blend stage. The earlier 720p set in `donut-video/` used an older renderer and is kept for history only.

## Extension: mirrors, glass and animated lights

`vtf_ext.cpp` adds mirror/glass transport and a light basis to the diffuse field. The method changed after the first prototype: low-resolution per-surfel directional maps made glass and mirror detail too soft to match the path tracer. The current version keeps the baked diffuse field and resolves specular paths with exact rays at view time.

- **Baked diffuse field with a light basis.** Diffuse surfels (320,000, 32 samples each) store one RGB radiance value per light. Changing light color or intensity is three multipliers at view time; no re-bake.
- **Exact mirror/glass against that field.** A pixel that sees a mirror or glass surface casts exact reflection or refraction rays through the scene geometry. A diffuse hit reads a weighted blend of nearby baked surfel basis values on the same triangle for the current light state. Reflection, refraction, Fresnel splitting and total internal reflection use exact ray tests; recursive branching stops at a fixed budget of 8 path segments. Specular edges are true geometric edges at pixel resolution with 2x2 supersampling.
- **Splat clipping and visibility.** Diffuse splats are clipped to their face at real outlines and sharp creases, and smooth shared edges stay open for blending. Each subpixel also casts one primary ray and accepts a splat only if it lies on the surface the camera actually sees (same normal and close depth), so a floor splat cannot spill across the bottom of a cube and block the cube face.

Run it:

```
g++ -O3 -march=native -pthread -std=c++17 -o vtf_ext vtf_ext.cpp
./vtf_ext solve   # bake, compare 4 light states vs own path tracer, render hero views
./vtf_ext ref     # 480x270 path-traced reference for the default light state
```

Gallery scene: diffuse room, tilted planar mirror, glass sphere (IOR 1.5), two diffuse cubes, three coloured ceiling lights (warm/red/blue). 2242 triangles. Field: 320,000 diffuse surfels, 23.2 MB.

Measured on 2 vCPU:

| light state | PSNR vs 256-spp path tracer (160x90) | RMSE |
|---|---|---|
| all | 37.26 dB | 0.01371 |
| warm | 37.24 dB | 0.01375 |
| red | 41.55 dB | 0.00837 |
| blue | 39.11 dB | 0.01108 |

Bake 170.6 s. View at 160x90 with 2x2 supersampling: about 0.45 to 0.54 s; at 480x270: about 3.2 s. The field is unchanged between light states. `extrun/compare_all.png` shows VTF left and path tracer right; `extrun/light_states.png` shows all/warm/red/blue from the same bake.

Known limits: diffuse radiance is stored per surfel and blended from nearby surfels on the hit triangle; it costs 32 samples per surfel at bake. Specular paths are traced at view time up to the 8-segment budget; view time at 480x270 is about 3.2 s. This is a hybrid (baked diffuse + view-time specular rays), not a fully baked specular transport field. The light basis covers a fixed set of three lights; a new light position still needs a new bake.

## Repository layout

- `THEORY.md`: the paper, with Theorems 1–4, proofs, limits and validation.
- `REPORT.md`: detailed prototype measurements and what is proven or not.
- `vtf.cpp`: the renderer, path tracer and test modes.
- `vtf_ext.cpp`: extension prototype that adds exact mirror/glass rays at view time and a linear light basis over three baked lights; outputs in `extrun/`.
- `cake_scene.py`: Blender script that builds the matching cake scene and exports `cake.obj`.
- `cakerun/`: cake scene assets (`cake.obj`, `cake_diff.ppm` extracted as PPM from the 2k albedo in `models/cake/`), final 1080p renders, comparison sheet and 10-angle sheet.
- `models/cake/`: source Poly Haven model (`strawberry_chocolate_cake`, CC0).
- `cornell_sheet.png`, `cornell_*.png`: Cornell room comparison images.
- `donut-video-1080p/`: 1080p donut turntable comparison (current renderer), sources and metrics.
- `donut-video/`: early 720p donut turntable comparison with the older renderer, kept for history; superseded by the 1080p set.
- `*.log`: raw run logs for the reported numbers.

## Cake model credit

`strawberry_chocolate_cake` from [Poly Haven](https://polyhaven.com/a/strawberry_chocolate_cake), CC0. The Blender script reduces its material to base color only so both renderers use the same diffuse scene.

## Status

Research prototype, one hard-coded scene per test (see Status above). `vtf.cpp`: diffuse surfaces, static geometry and static lights. `vtf_ext.cpp`: adds exact mirror/glass rays against the baked diffuse field and switching between K baked lights without a re-bake. Changing the camera or the light state needs no re-bake; adding new geometry or new light positions needs a new bake.
