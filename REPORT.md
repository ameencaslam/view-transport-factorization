# VTF prototype report

Test of the View–Transport Factorization theory (see `THEORY.md`).
Verdict: **the view-stage claims are supported by working code and quantitative measurements on the fixed test scenes; the formal statements and proofs are in `THEORY.md`. The memory and bandwidth claims are not proven. The prototypes with the strongest pictures (donut, mirror/glass) are hybrids with primary rays and are not pure tests of the scan–sort–blend view stage.**

## Machine and build

- 2 vCPU, 7.5 GB RAM, no GPU, Debian 12, g++ 12.2.0.
- Build: `g++ -O3 -march=native -std=c++17 -o vtf vtf.cpp` (single file, no dependencies).
- No Rust toolchain on this machine, so C++17. No hand-written assembly: the view stage is memory access plus blend, compiler auto-vectorizes; assembly was not expected to change the result.

## What changed from the first pass

1. **Kernel replaced.** The front-to-back alpha kernel from pass 1 failed the error law (error stalls near 0.05 on a planar patch) and produced ragged edges. The view kernel is now a normalized, depth-referenced Gaussian splat:
   - front-to-back global sort on `(depth16 << 16) | tile`, so every pixel sees surfels in true depth order (tile-local sort alone broke at tile borders in pass 1);
   - the first surfel at a pixel sets its reference depth and normal; later surfels accumulate only if they are not farther than the depth tolerance: `8r + 0.003 z + 0.0002` for similar normals (dot > 0.85), and `r + 0.0008 z + 0.0002` for different normals. This removes occluded surface bleed (a box occluder works);
   - colour is the weight-normalized average of the accepted surfels, so there is no alpha saturation bias.
2. **Second scene.** A diffuse box (x 0.25..0.45, y 0..0.35, z 0.25..0.5) was added inside the room. The ceiling now has a hole so the light quad is flush with it, with no near-field NEE singularity.
3. **Emitters are analytic polygons in the view stage.** Surfel sampling covers reflecting surfaces only (S surfels, 48 bytes each). Emitter triangles travel with the field as a tiny polygon list and are projected, 4x4 supersampled, depth-tested against the surfel layer and composited. This removed the 1 px halo and cut full-image RMSE from 0.15 to 0.065 (main view) and 0.025 (second view). Cost: 2 triangles.
4. **Bake noise.** Neighbour smoothing: each surfel's radiance is averaged with same-radius surfels within 2.2r, for 2 iterations (16 for the larger radius groups). The example uses 256 bake samples.

## Example: diffuse Cornell room with an occluding box, 200x150, 2 vCPU

One camera-independent bake: S = 150,000 surfels, 7.2 MB field, 36.7 s at 256 spp.
Two different cameras use the same field.

| view | VTF view time | full-image RMSE vs 1024-spp PT | RMSE away from emitter edge |
|---|---|---|---|
| main camera (light in frame) | 21.5 ms | 0.0650 | 0.0138 |
| second camera (light off frame) | 18.1 ms | 0.0249 | 0.0179 |

Reference: CPU path tracer, same scene, 200x150, 1024 spp reference (33.6 s per image).

PT convergence on the main camera (same run):

| PT spp | time (s) | full RMSE | RMSE away from edge |
|---|---|---|---|
| 16 | 0.57 | 0.0655 | 0.0401 |
| 32 | 1.12 | 0.0451 | 0.0287 |
| 64 | 2.19 | 0.0351 | 0.0205 |
| 128 | 4.30 | 0.0242 | 0.0150 |
| 256 | 8.51 | 0.0186 | 0.0112 |
| 512 | 16.87 | 0.0133 | 0.0086 |

- Away from the emitter boundary, a 21.5 ms VTF view matches 128-spp PT (4.30 s, RMSE 0.0150): **200x faster per view**.
- On the second camera (no emitter edge in frame) the full image matches 128-spp PT (0.0249 vs 0.0242 at 4.30 s): **237x faster per view**.
- On the main camera's full image, the 21.5 ms VTF view matches about 16-spp PT (0.0655 at 0.57 s): **26x faster**. The remaining full-image error is 76 pixels with a channel above 0.5, along the box silhouette and top edge, where the half-surfel-radius kernel (0.5 px floor) and the box corner z-tolerance bleed a little. This is a real discretization limit of the current kernel.
- Bake is not free: 36.7 s for this field. Break-even against 128-spp PT (4.3 s per frame) is about 9 views (36.7 / (4.3 - 0.0215)). A 64-spp bake would take about 9 s if time scaled linearly with samples (estimate, not run in this log) and would break even in about 2–3 views; its error was not measured here.

Images: `cornell_sheet.png` (left VTF, right PT; top main camera, bottom second camera).

## Test 1: convergence law (Theorem 4), normalized splat, 256x256, analytic smooth field

Lambda = 0.3695 measured numerically. `errorlaw.log`:

| m | S | r (px) | RMSE | max error | Lambda * r |
|---|---|---|---|---|---|
| 32 | 1024 | 5.657 | 0.00058 | 0.00661 | 0.01633 |
| 64 | 4096 | 2.828 | 0.00019 | 0.00289 | 0.00817 |
| 128 | 16384 | 1.414 | 0.00007 | 0.00107 | 0.00408 |
| 256 | 65536 | 0.707 | 0.00004 | 0.00075 | 0.00204 |
| 512 | 262144 | 0.354 | 0.00004 | 0.00074 | 0.00102 |

- Max error is below Lambda * r at every density. PASS.
- Error falls with radius; mean log-log slope 0.94 (linear, limited by the 0.9-px sigma floor at high density). PASS for the bound as stated.
- The old alpha kernel still fails this test (error floor around 0.05); the normalized kernel is required.

## Test 2: view-stage scaling (Theorem 3), 320x240, best of 5

Scaling with S (P = 76,800):

| S | keys (s) | sort (s) | blend (s) | total (s) |
|---|---|---|---|---|
| 10000 | 0.000075 | 0.000044 | 0.012236 | 0.012355 |
| 25000 | 0.000193 | 0.000108 | 0.014610 | 0.014911 |
| 100000 | 0.000773 | 0.000433 | 0.020805 | 0.022011 |
| 400000 | 0.003109 | 0.001942 | 0.061283 | 0.066334 |

- Keys and sort are linear in S (41x and 44x for 40x S). No log N term. PASS.
- Blend grows sublinearly (5x for 40x S). The blend loop skips surfels rejected by the depth test or the weight threshold. Total 5.4x for 40x S.

Scaling with P (S = 100,000):

| W x H | P | keys (s) | sort (s) | blend (s) | total (s) |
|---|---|---|---|---|---|
| 160x120 | 19200 | 0.000804 | 0.000369 | 0.012957 | 0.014130 |
| 320x240 | 76800 | 0.000767 | 0.000433 | 0.020848 | 0.022048 |
| 640x480 | 307200 | 0.000763 | 0.000473 | 0.056401 | 0.057638 |

- Keys and sort independent of P. Blend rises with P (4.4x for 16x pixels, with a constant part). PASS for the pass model.

## Cake test, 1080p (final)

Model: Poly Haven `strawberry_chocolate_cake` (CC0), 27,054 tris, 2k albedo. Same scene, same camera (1920x1080), diffuse only, one 0.5 m square emitter, no denoise. Blender 4.2.9 LTS Cycles CPU at 192 spp, 4 bounces. VTF: S = 1,800,000 surfels (900k cake, 900k ground), 72 bake samples per surfel with low-discrepancy light and bounce sampling, path depth 4 (up to three indirect diffuse bounces), 2x2 view supersampling (internal 3840x2160 then box filter).

| | VTF | Blender Cycles |
|---|---|---|
| bake / render time | 220.3 s bake | 209 s render |
| view time (1920x1080, 2x2 SS) | 1.55 s (keys 29 ms, sort 10 ms, blend 1.51 s) | pays full render per frame |
| field size on disk | 86.4 MB (48 B per surfel) | n/a |
| image error vs Blender | RMSE 0.0375, MAE 0.0104, PSNR 28.52 dB | reference |
| cake region RMSE / MAE | 0.0970 / 0.0416 | reference |
| ground top region RMSE / MAE | 0.0046 / 0.0035 | reference |

Changes that closed the gap from the first 640x480 cake test (PSNR 17.9 dB):

1. **Display transform matched to Blender Standard.** The old output applied Reinhard tone mapping; now the view stage clips linear light and applies the sRGB curve, the same transfer Blender's Standard view uses.
2. **No surface mixing at silhouettes.** Each pixel takes its depth reference, normal and tolerance from the first (nearest) surfel it receives. Nearby surfels within the depth tolerance are averaged; the tolerance is loose for similar normals (dot > 0.85) and tight for different normals, so separate surfaces keep only the nearer one. Back-facing surfels are culled. This removed the ghosted cake base and the translucent rim.
3. **Smooth ground, crisp cake.** The ground uses low-discrepancy (Halton) coverage of the whole plane instead of random points, and the large ground surfels are smoothed with same-radius neighbours.
4. **Deterministic bake quadrature.** Direct light, bounce directions and secondary light samples use Halton points instead of random draws, which cut bake noise at the same sample count. Ground radiance gets 16 smoothing passes; cake radiance gets 2 so texture detail stays sharp.
5. **2x2 supersampling in the view stage** gives clean anti-aliased edges at 1080p, and the extraction now uses the original 2k albedo.

Remaining differences: the contact shadow under the cake is softer, the rim has a faint dithered edge from surfel tails, and red saturation is slightly lower in the strawberries. The overall ground and framing match closely.

## Test 3 (not proven): memory and bandwidth claims

- Field is 48 bytes per surfel (7.2 MB for S = 150,000, 19.2 MB for S = 400,000). A BVH over the same room is far smaller. The bytes-per-surfel floor was not reduced. Compression was not tried.
- No hardware counters were available on this machine, so memory stalls were not measured. At S = 400,000 the 320x240 view took 0.0663 s and touched 20,428,800 bytes of keys and surfels (`scale.log`, bytes_touched), an effective rate of about 308 MB/s, well below sequential bandwidth. The view stage is still dominated by blend arithmetic and scatter. "Bandwidth-bound" is UNPROVEN.

## Verdict on the theory, point by point

- **Supported by code and measurement:** the factorization (one bake, camera-independent field, two cameras rendered from the same field), the scan–sort–blend cost model measured on `vtf.cpp` (linear in S for keys and sort, independent of P, no log N; blend scales with P), the convergence law for a normalized Gaussian splat kernel on one smooth analytic field (tested without the depth test), and the view-stage speed win over a CPU path tracer at matched error on a diffuse scene with an occluder: 200x on the main camera away from the emitter edge, 237x on the second camera's full image.
- **Not proven:** bandwidth-bound view stage, memory reduction per surface sample, pure scan–sort–blend behavior in the donut and mirror/glass prototypes (both cast primary BVH rays per sample; the mirror/glass one also casts exact specular rays), rough glossy/specular transport (baked field is diffuse only), dynamic scenes (would re-bake), hard silhouette accuracy (box edge error limits main-view full RMSE to 0.065; emitter edges need analytic rasterization), and the Theorem 4 bound near hard shadow edges (the regularity assumption fails there).
- **Lesson for a next theory:** the factorization and the batched view stage work and are fast; the real costs moved to the offline bake (tens of seconds per scene) and to the field size (48 B per surfel). The memory wall is still there, now in field storage and bake cost, not in ray traversal. Any next theory should attack surfel compression and bake amortization (or a cheaper way to build the field), and handle non-diffuse BRDFs.

## What would strengthen it next

1. Compress the field (quantized position on surface, 16-bit radiance) and measure the new view cost.
2. Replace the box-corner z tolerance with per-surfel slope tolerance or an edge-aware depth test to remove the remaining silhouette bleed.
3. Add a glossy or mirror surface to test direction-dependent radiance.
4. Measure hardware stalls and delivered bandwidth on a machine with perf counters.

## Files

- `vtf.cpp`, `errorlaw.log`, `scale.log`, `scalep.log`, `cornell_final.log`, `full_run.log` (128 spp run), `cornell_sheet.png`, `cornell_vtf.png`, `cornell_ref.png`, `cornell_vtf2.png`, `cornell_ref2.png`.
- `vtf_ext.cpp`, `extrun.log`, `extrun/compare_all.png`, `extrun/light_states.png`, `extrun/hero_*.png`, `extrun/crop_cube*.png` (mirror/glass extension).
- 720p donut set: `donut-video/` (videos, contact sheet, per-frame metrics, sources, zip).
- 1080p donut set: `donut-video-1080p/` (videos, contact sheet, crops, metrics, sources, zip).
- Cake test (1080p): `cake_scene.py`, `cakerun/cake.obj`, `cakerun/cake_diff.ppm`, `cakerun/vtf_1080.png`, `cakerun/blender_1080.png`, `cakerun/compare_1080.png`, `cakerun/vtf_1080.log`, plus the earlier 640x480 files `cakerun/vtf_final.png`, `cakerun/blender_final.png`, `cakerun/compare.png` and the 10-angle renders `cakerun/angles/angle_01.png` to `angle_10.png`.
- Render PPMs (other than the committed texture `cakerun/cake_diff.ppm`), `.bin` fields and compiled binaries are generated by the commands in `README.md` and are not committed. PNG images and logs listed above are committed.

## Extension: mirror, glass and a linear light basis (`vtf_ext.cpp`)

Result: mirror, glass and changing lights now work in the same gallery scene, and the current design matches the own path tracer closely (37.36 to 41.62 dB PSNR across the four light states). An earlier directional-map design reached 30.5 to 35.3 dB and looked softer. Two designs were tried.

First design (directional surfel maps). Mirror and glass surfels stored a 20 x 20 octahedral radiance map per light. This worked but did not match the reference visually: the map texel is about 10 degrees, so mirror reflections and glass refraction were soft, and the visible outlines needed splat clipping. After clipping outlines and fixing an inward-normal bug in the half of the sphere mesh, PSNR was 30.5/32.0/35.3/32.1 dB, still visibly softer than the path tracer.

Second design (current, hybrid specular rays). Only diffuse surfels are baked (320,000 surfels, 32 samples, linear basis over 3 lights). At view time, diffuse pixels are splatted and clipped as before. Pixels that see mirror or glass cast exact reflection/refraction rays through the scene; a diffuse hit reads the nearest surfel radiance basis (uniform grid lookup on the same triangle) for the current light state. Reflection and refraction directions, Fresnel splitting and total internal reflection use exact ray tests. Recursive branching stops at a fixed budget of 8 path segments; a diffuse hit returns the baked surfel value. This makes mirror edges, reflections and glass refraction pixel-sharp like the path tracer, and the diffuse field only has to carry smooth diffuse radiance. Diffuse pixels also cast one primary visibility ray and accept a splat only if its normal matches the visible surface and its depth is close; this fixed dark blobs at the bottom edge of the cube, where floor splats had spilled over the cube face and blocked it in the old depth sort.

Results (2 vCPU, 160x90 metrics vs own 256-spp path tracer, 480x270 hero):
- all lights: PSNR 37.43 dB, RMSE 0.0135
- warm: 37.36 dB, 0.0136
- red: 41.62 dB, 0.0083
- blue: 39.08 dB, 0.0111

Bake 167.1 s; field 23.2 MB (only diffuse surfels). View 0.26-0.27 s at 160x90 with 2x2 SS; about 1.8 s at 480x270 with 2x2 SS. No re-bake between light states. In the comparison image the VTF side is smoother than the grainy 96-spp path-traced reference, and the glass and mirror shapes match.

Trade-offs and limits:
- Specular is no longer stored in the baked field; it is resolved by exact rays only on the pixels that see mirror or glass, using the baked diffuse field for diffuse hits. This is a hybrid renderer. View time at 480x270 with 2x2 supersampling is about 1.8 s, because every sample takes a primary ray and mirror/glass pixels take extra exact rays.
- Diffuse radiance is interpolated from the nearest surfel on the hit triangle; smooth faces come out clean, but fine diffuse detail is limited by surfel density.
- The light basis is a fixed set of three discrete lights. Intensity and colour of those lights animate for free; a new light position needs a new bake.
- Animated geometry is still unsupported.

Artifacts: `extrun/compare_all.png` (VTF left, PT right), `extrun/light_states.png` (same bake, four light states), `extrun.log`.

## Donut turntable, 1080p, 120 frames (honest comparison)

Same scene as the 720p donut run: glazed donut on a plate over a table, three 0.8 m area lights, camera orbiting 360 degrees over 120 frames at 24 fps with animated light colour and strength. Output 1920x1080. Both renderers were configured to be as good as practical on this 2-vCPU machine, without tuning one to look like the other.

- Blender 4.2.9 Cycles, CPU, 2 threads: 32 samples max, adaptive sampling (threshold 0.02, min 16 samples), OpenImageDenoise, up to 12 bounces (4 diffuse, 4 glossy, 4 transmission). 45.6 to 54.3 s per frame, 5718.8 s for 120 frames (47.66 s average).
- VTF: one bake of 2,000,000 surfels with 48 direct and 24 indirect samples per surfel, up to two indirect diffuse bounces (path depth 3) per indirect sample (216.21 s). View: gather renderer with an adaptive kernel width, 1.4 x surfel radius on small parts, 1.8 on the plate, 2.0 on the table; 8x8 jittered supersampling on edge pixels; 2 threads. The view stage casts one primary visibility ray per sample through a BVH and reads surfels from a uniform grid, so this renderer is a hybrid, not the pure scan–sort–blend stage of `vtf.cpp`. 10.7 s per frame, about 1284 s for 120 frames. Total with bake about 1500 s, about 3.8x less than Blender on the same frames.

Quality: mean PSNR 34.27 dB against the Blender frames, min 33.38 dB (frame 52), max 36.50 dB. The metric is a closeness measure to this Blender render with a denoiser, not a ground truth.

What is honest about the comparison:
- Smoothness was the main gap in the first pass. A wider gather kernel smooths the plate and table with no blur penalty on the donut, and matched soft shadows closely. The plate outer rim band is still slightly more mottled than Blender, which has a denoiser.
- Speed: the first speed pass marked every pixel where two triangles meet as an edge. The donut has thousands of small triangles, so almost its whole surface took the expensive supersampling path. The edge test now uses the part boundary, depth jump, normal change and lighting jump. Edge pixels fell from about 165,000 to about 36,000 per frame. This made room for 8x8 edge supersampling instead of 6x6 while cutting frame time from 19.8 s to 10.7 s. PSNR stayed the same (34.26 to 34.27 dB).
- The plate tone is slightly brighter and warmer than Blender's (mean RGB 255, 244, 206 vs 255, 232, 196 at frame 0). A 64-sample reference from our own path tracer sits closer to the VTF value, so this is a renderer tone difference, not a VTF error.
- No isolated near-black speckle pixels remain in any of the 120 frames (checked as a dark pixel with bright neighbours; zero in the 120 frames). The last ones came from smooth normals at the bottom of the plate rim wall hiding valid surfels; the gather filter now also accepts the face normal and has a last-resort nearest lit surfel on the same part.
- The scene is all diffuse, so Blender's glossy/transmission and caustic features are not exercised. Its denoiser and adaptive sampling are.
- VTF's bake covers static geometry, static light positions and diffuse response. Only camera motion and light colour/strength change over the 120 frames.
- The VTF view time per frame was about 10.1 to 12.6 s across the run; 10.7 s is the average used.

Artifacts are in `donut-video-1080p/` (videos, comparison video, contact sheet, crops, metrics, source).
