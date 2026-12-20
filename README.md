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

`vtf_ext.cpp` adds two things the core renderer does not have:

- **Non-diffuse surfaces.** Mirror and glass surfels store a small octahedral directional radiance map (R x R texels, R = 20) instead of one diffuse color per light. The bake traces reflection/refraction at those surfels; the view stage looks up the outgoing direction of the camera ray per surfel. Reflections and refraction (with Fresnel splitting and total internal reflection) are therefore correct for any camera without a re-bake.
- **Changing lights without a re-bake.** Every surfel stores a linear basis over K lights: its response to each light is baked once (mirrors/glass per directional texel), and a light state is just K multipliers applied at view time.

Run it:

```
g++ -O3 -march=native -pthread -std=c++17 -o vtf_ext vtf_ext.cpp
./vtf_ext solve   # bake, compare 4 light states vs own path tracer, render hero views
./vtf_ext ref     # 480x270 path-traced reference for the default light state
```

Gallery scene: diffuse room, tilted planar mirror, glass sphere (IOR 1.5), two diffuse cubes, three coloured ceiling lights (warm/red/blue). 2242 triangles. Default field: 180,000 diffuse + 3,600 mirror + 3,000 glass surfels = 186,600 surfels, 103.9 MB.

Measured on 2 vCPU:

| light state | PSNR vs 256-spp path tracer (160x90) | RMSE |
|---|---|---|
| all | 30.51 dB | 0.0298 |
| warm | 32.03 dB | 0.0250 |
| red | 35.33 dB | 0.0171 |
| blue | 32.06 dB | 0.0250 |

Bake 179.4 s (including the path-traced references; surfel bake itself is part of the timed loop). View stage at 480x270 with 2x2 supersampling: about 0.10 to 0.12 s per light state, field is unchanged between states, so switching or animating lights is a uniform multiply per light (`keys`/`sort`/`blend` split is in `extrun.log`). `extrun/compare_all.png` shows VTF left and path tracer right; `extrun/light_states.png` shows all/warm/red/blue from the same bake.

The view stage clips each splat to its own face at outlines and sharp creases (for example the mirror border and cube edges), while leaving smooth shared edges open for blending. This removes the spiky edges. Known limits: directional maps are low resolution (20x20) and specular surfels are large, so glass and mirror detail is still soft at 480x270. The linear light basis scales with the number of lights and bakes each light separately (K = 3 here); it is not a free-form continuous light parameterisation yet.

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

Research prototype. `vtf.cpp`: diffuse surfaces, static geometry and static lights. `vtf_ext.cpp`: adds mirror/glass directional surfels and switching between K baked lights without a re-bake. Changing the camera needs no re-bake; adding new geometry or new light positions needs a new bake.
