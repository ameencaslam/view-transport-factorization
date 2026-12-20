# View–Transport Factorization (VTF)

A theory and a working CPU prototype for rendering that moves light transport out of the view loop.

The idea: light transport does not depend on the camera. Bake the scene once into a flat **transport field** of surfels. Then render any camera angle by scanning, sorting and blending that field. No ray tracing, no tree traversal, no Monte Carlo noise in the view stage.

Read the full paper: [THEORY.md](THEORY.md).

## Results at a glance

| test | result |
|---|---|
| Diffuse Cornell room, 150k surfels, 200x150 | bake 36.7 s; view 21.5 ms (main) and 18.1 ms (second camera); 200x–237x faster per view than a CPU path tracer at matched error away from hard edges |
| Textured cake, 1.8M surfels, 1920x1080 | bake 220.3 s; view 1.55 s (2x2 supersampled); PSNR 28.5 dB vs Blender Cycles (192 spp) |
| Convergence law | max error stays under Λ·r at every density on a smooth analytic field |
| View scaling | keys and sort linear in surfel count S, independent of pixel count P; no log N term measured |

What is not proven: the view stage is not yet shown to be bandwidth-bound, the field is larger than a BVH (48 bytes per surfel), and only diffuse surfaces are supported. See [THEORY.md](THEORY.md) section 7 and [REPORT.md](REPORT.md).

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
./vtf scale field_100000.bin
./vtf scalep field_100000.bin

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


## Extension: mirrors, glass and animated lights

`vtf_ext.cpp` adds mirror/glass transport and a light basis to the diffuse field. The method changed after the first prototype: low-resolution per-surfel directional maps made glass and mirror detail too soft to match the path tracer. The current version keeps the baked diffuse field and resolves specular paths with exact rays at view time.

- **Baked diffuse field with a light basis.** Diffuse surfels (320,000, 32 samples each) store one RGB radiance value per light. Changing light color or intensity is three multipliers at view time; no re-bake.
- **Exact mirror/glass against that field.** A pixel that sees a mirror or glass surface casts an exact reflection or refraction ray through the scene geometry. A diffuse hit reads the nearest baked surfel basis for the current light state. Fresnel splitting, total internal reflection and recursive bounces are handled exactly. Specular edges are true geometric edges at pixel resolution with 2x2 supersampling.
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
| all | 37.43 dB | 0.0135 |
| warm | 37.36 dB | 0.0136 |
| red | 41.62 dB | 0.0083 |
| blue | 39.08 dB | 0.0111 |

Bake 167.1 s. View at 160x90 with 2x2 supersampling: about 0.26 to 0.27 s; at 480x270: about 1.8 s. The field is unchanged between light states. `extrun/compare_all.png` shows VTF left and path tracer right; `extrun/light_states.png` shows all/warm/red/blue from the same bake.

Known limits: diffuse radiance is stored per surfel and interpolated by nearest surfel, so diffuse shading is smoother than the 256-spp reference and costs 32 samples per surfel at bake. Specular paths are exact at view time, which is why view time rose from 0.1 s to about 1.8 s at 480x270; this is a hybrid (baked diffuse + exact specular), not a fully baked specular transport field. The light basis covers a fixed set of three lights; a new light position still needs a new bake.

## Repository layout

- `THEORY.md`: the paper, with Theorems 1–4, proofs, limits and validation.
- `REPORT.md`: detailed prototype measurements and what is proven or not.
- `vtf.cpp`: the renderer, path tracer and test modes.
- `vtf_ext.cpp`: extension prototype for mirror/glass directional surfels and linear light basis; outputs in `extrun/`.
- `cake_scene.py`: Blender script that builds the matching cake scene and exports `cake.obj`.
- `cakerun/`: cake scene assets (`cake.obj`, `cake_diff.ppm` extracted as PPM from the 2k albedo in `models/cake/`), final 1080p renders, comparison sheet and 10-angle sheet.
- `models/cake/`: source Poly Haven model (`strawberry_chocolate_cake`, CC0).
- `cornell_sheet.png`, `cornell_*.png`: Cornell room comparison images.
- `*.log`: raw run logs for the reported numbers.

## Cake model credit

`strawberry_chocolate_cake` from [Poly Haven](https://polyhaven.com/a/strawberry_chocolate_cake), CC0. The Blender script reduces its material to base color only so both renderers use the same diffuse scene.

## Status

Research prototype. `vtf.cpp`: diffuse surfaces, static geometry and static lights. `vtf_ext.cpp`: adds exact mirror/glass rays against the baked diffuse field and switching between K baked lights without a re-bake. Changing the camera or the light state needs no re-bake; adding new geometry or new light positions needs a new bake.
