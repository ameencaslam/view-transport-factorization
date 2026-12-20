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

## Repository layout

- `THEORY.md`: the paper, with Theorems 1–4, proofs, limits and validation.
- `REPORT.md`: detailed prototype measurements and what is proven or not.
- `vtf.cpp`: the renderer, path tracer and test modes.
- `cake_scene.py`: Blender script that builds the matching cake scene and exports `cake.obj`.
- `cakerun/`: cake scene assets (`cake.obj`, `cake_diff.ppm` extracted as PPM from the 2k albedo in `models/cake/`), final 1080p renders, comparison sheet and 10-angle sheet.
- `models/cake/`: source Poly Haven model (`strawberry_chocolate_cake`, CC0).
- `cornell_sheet.png`, `cornell_*.png`: Cornell room comparison images.
- `*.log`: raw run logs for the reported numbers.

## Cake model credit

`strawberry_chocolate_cake` from [Poly Haven](https://polyhaven.com/a/strawberry_chocolate_cake), CC0. The Blender script reduces its material to base color only so both renderers use the same diffuse scene.

## Status

Research prototype. Diffuse surfaces, static geometry and static lights. Changing the camera needs no re-bake; changing geometry or lights needs a new bake.
