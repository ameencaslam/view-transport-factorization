# View–Transport Factorization (VTF)

### A theory for rendering that removes the memory-latency wall from the view stage

This paper does four things. It names the exact assumptions the current core rests on. It proves where the memory floor of the current core comes from. It proves a factorization that moves light-transport work out of the render loop. It states the floor of the new method honestly, and the experiments that can falsify it.

Every claim is marked as **Theorem** (proved here), **Consequence**, **Estimate** (arithmetic, not a theorem), or **Open**. Nothing is asserted without one of these marks.

---

## 0. The model

We work in the standard **two-level I/O model** of Aggarwal and Vitter (1988) and the **cache-oblivious model** of Frigo, Leiserson, Prokop and Ramachandran (1999). Memory is split into a cache of size M words and external memory, in blocks of B words. Computation is free; the cost is the number of block transfers (I/Os). A **scan** of N words costs scan(N) = Θ(N/B) I/Os. A **comparison sort** costs sort(N) = Θ((N/B) log_{M/B}(N/B)) I/Os, and that is optimal. A **radix sort** over fixed-size w-bit words costs O(D · N/B) I/Os for D fixed passes. Sources: [Aggarwal–Vitter via Demaine's survey](https://erikdemaine.org/papers/BRICS2002/paper.pdf), [I/O model survey (Vitter)](https://www.ittc.ku.edu/~jsv/Papers/Vit.IO_book.pdf), [cache-oblivious overview](https://cs.au.dk/~gerth/papers/swat04invited.pdf).

Latency L is the time of one dependent access that misses the cache. In this model a sequential block transfer amortizes L over B words; a pointer chase pays L per probe.

**Definitions.** A scene with static geometry and materials is surface set M with area |M| and triangles N. The camera is any operator C. A pixel value is a weighted integral of incoming radiance over a pixel footprint, lens aperture and shutter interval. A renderer takes (M, lights, C, resolution P) and returns P pixel words.

**The core being examined.** Most production ray tracers (Cycles, LuxCore, Arnold) and GPU ray-tracing units centre on one operation: *a ray searches a spatial index for the nearest triangle, reading memory at each step*. Embree is a CPU ray-tracing kernel library used inside several of these renderers. We call this the **search core**.

---

## 1. The five assumptions in the search core, and which ones are optional

| # | Assumption | Where it came from | Status |
|---|---|---|---|
| A1 | The scene is a set of triangles | 1960s display hardware; Appel 1968 | Convention |
| A2 | Visibility = the nearest intersection of a ray with a triangle | Appel 1968; Whitted 1980 | Optional |
| A3 | Acceleration = a tree searched per query | Rubin & Whitted 1980; Goldsmith & Salmon 1987 | Optional |
| A4 | Transport is recomputed from each image sample | Kajiya 1986; path tracing | Optional |
| A5 | Noise is intrinsic, so cost grows as 1/ε² | Monte Carlo estimators | Optional |

A1 is a storage convention. A2 and A3 are one way to get visibility. A4 ignores that light transport does not depend on the camera. A5 is a property of one estimator, not of rendering. The rest of this paper removes A2 and A3 from the view stage, and uses A4's exact structure to do it.

---

## 2. Theorem 1: Factorization (transport does not depend on the camera)

**Theorem 1.** Let K be the light transport operator of a fixed scene: (K L)(x, ω) = ∫ f(x, ω, ω′) L(x′, ω′) G(x, x′) dω′. Let L_e be emitted radiance. If the scene does not gain energy (spectral radius of K below 1), the steady-state surface radiance is

  L = (I − K)⁻¹ L_e = Σ_{n≥0} K^n L_e,

and this operator does not depend on the camera. The camera enters only through a linear functional C on L that integrates radiance over pixel area, aperture and shutter. Therefore the exact camera image is

  I_C = C(L) = C((I − K)⁻¹ L_e).

**Proof.** The rendering equation (Kajiya 1986) is L = L_e + K L. Rearrange: (I − K) L = L_e. Energy conservation gives a convergent Neumann series, so the inverse exists. K contains geometry (visibility G) and materials (BRDF f). Neither mentions the camera. C contains only camera parameters (pixel footprint, lens, shutter). Composition is linear. ∎

**Consequence 1.** Evaluating (I − K)⁻¹ L_e is camera-independent work. A renderer may do it once into a stored **transport field**, then serve every later view by applying C alone, with no light-transport evaluation per view.

**Consequence 2.** The expensive half of rendering can be moved to an offline bake. The online half is a pure linear projection.

**Open.** For completely dynamic geometry or animated lights the field changes, and the factorization degrades to per-frame or incremental re-bake. That limit is real and is stated, not hidden.

---

## 3. Theorem 2: The independent-search wall (why the memory bottleneck exists)

**Theorem 2.** Consider any algorithm that answers each visibility query separately by searching a comparison-based hierarchical spatial index (in particular any BVH). Encode a scene of N disjoint thin parallel slabs (two triangles each) along an axis. One ray-shooting query in that scene answers a predecessor query among N breakpoints. In the I/O comparison model, predecessor needs Ω(log_B N) block transfers per query with O(N) space. Therefore:

1. One independent ray query costs Ω(log_B N) I/Os on average, and O(log_B N) is achievable (BVH, B-tree).
2. If the probes are sequentially dependent (each next node address depends on the previous node read, as in every BVH descent), time per query is at least Ω(L · log_B N).
3. For an image of P pixels and K samples per pixel, the independent-search paradigm costs Ω(P K log_B N) I/Os, and when each dependent miss costs up to L, up to Ω(P K L log_B N) latency-bound time.

**Proof.** (1) The reduction is standard: ask whether the ray at height y hits the first slab covering y; the answer identifies the predecessor of y among the sorted slab coordinates. The comparison I/O lower bound for predecessor is Ω(log_B N) with O(N) space (Aggarwal–Vitter; see also [Vitter's survey](https://www.ittc.ku.edu/~jsv/Papers/Vit.IO_book.pdf)). Upper bound is the B-tree/BVH search. (2) In a BVH the next address is a function of the previous node's contents. Each miss must complete before the next request exists, so the probes cannot overlap. (3) Statement 3 is a consequence of statements 1 and 2, multiplied by the number of queries, not a separate lower bound. ∎

**Consequence 3 (the wall is in the paradigm).** Theorem 2 is a lower bound for a class of algorithms: independent queries through a comparison-based search index. It does not bound batched queries, whole-scene passes, or data outside a search tree. The 2023 measurement agrees with the model: Kim et al. (Sejong University) found ray tracing is limited by memory latency rather than DRAM bandwidth on both CPU (Embree) and GPU (RT cores), with ray divergence as the root cause ([paper](https://prism.sejong.ac.kr/dossa-5/dossa_paper/paper3_hansung-kim-cost-of-divergence-for-ray-tracing-camera-ready-2nd.pdf)).

**Consequence 4.** Removing the wall requires removing A2 and A3, not making the tree faster. A faster tree is an optimization inside a proved lower bound.

---

## 4. Theorem 3: The scan–sort–blend render stage

Now define the alternative core. Bake stage uses any tools (rays allowed). Render stage uses only flat arrays and three pass types: **scan**, **bucket pass**, **blend**.

**Definitions.** A surfel is a surface element with position p_j, normal n_j, radius r_j and a stored radiance function ℓ_j(ω) over outgoing directions (low-order spherical harmonic vector of k coefficients). The transport field is the flat array F = (f_0, …, f_{S−1}) of surfels in a fixed spatial order, each f_j of fixed size. The view stage:
- **Pass 1 (keys).** Scan F once; for each surfel compute its 2D projected position, tile id and depth bucket id. Write (tile, depth, j) to a key array. Cost: scan(S).
- **Pass 2 (bucket sort).** Two fixed radix passes on tile bits and depth bits (D passes, D = 2 for typical values). Cost: D · scan(S).
- **Pass 3 (blend).** Scan the sorted array; read each surfel's SH vector, evaluate ℓ_j at the view direction (k multiply-adds), blend into tile buffers of size O(tile); write P pixel words. Cost: scan(S) + scan(P).

**Theorem 3.** The view stage computes the discretized image in O(D · S/B + P/B) I/Os for fixed key widths, where D is the number of radix passes for the tile and depth buckets. Its source accesses are sequential in all passes. Its only data-dependent address step is the radix scatter, which is deterministic given the geometry precomputed in Pass 1 and uses a fixed number of passes.

**Proof.** Each pass reads a flat array in index order, so by definition it costs Θ(length/B) I/Os. Radix sort over fixed-width keys is non-comparison and needs D passes independent of S. For the blend bound, assume each surfel covers at most a constant number of pixels; then each surfel is touched a constant number of times and the blend work is O(S + P). If surfels are magnified by a large factor, the blend work is Σ_j O((r_j · magnification_j)²), bounded by P per tile but not by O(S + P). The asymptotic statement is for a bounded splat footprint. ∎

**Consequence 5.** Total view cost is Θ((S + P)/B) I/Os with D constant. There is no log_B N term, no per-ray pointer chase, no branch on ray direction.

**Consequence 6 (the access pattern).** Every pass is **value-oblivious**: the addresses it reads depend only on array indices. Radiance values never choose an address. Sequential prefetch and wide SIMD apply, in contrast to the dependent load chain of Theorem 2.

**Open.** The radix scatter writes D keys per surfel (charged as sequential passes over the key arrays). The number of passes D, tile size and depth bucket count set the constant. The prototype uses 4 radix passes of 8 bits over a 32-bit key (tile and depth). A flat scan–sort–blend view stage is implemented for the Cornell and cake tests in `vtf.cpp`; it normalizes by weight and applies the depth test after the sort. The donut and mirror/glass prototypes are hybrids: they cast one primary visibility ray per sample through a BVH and read surfels by grid lookup, so they do not demonstrate this I/O bound (see section 7).

---

## 5. Theorem 4: Convergence of the transport field (the approximation is provable, not guessed)

**Assumption (regularity).** On each smooth chart of the surface, the stored exit radiance L(x, ω) is Lipschitz in x with constant Λ for each fixed ω. This is an explicit assumption, not a consequence of bounded geometry: a hard shadow boundary, a contact edge or any visibility discontinuity inside a chart breaks it. Material seams and silhouettes are chart boundaries. On smooth diffuse regions with soft area lights the assumption is a useful model; near hard shadow edges and contact lines it can fail, and those regions are a known limitation of the bound.

**Theorem 4.** Under that assumption, sample the surface at points x_j (one surfel each) with covering radius r, meaning every surface point is within distance r of some x_j. Approximate L(x, ω) by L(x_j, ω) on each surfel. Then for every point and direction

  |L(x, ω) − L(x_j, ω)| ≤ Λ · r,

and the produced image differs from the exact image by at most Λ · r per pixel. To reach error ε it suffices to choose r = ε/Λ. A uniform grid at spacing about r uses S = O(|M| / r²) = O(|M| Λ² / ε²) surfels. Any covering by disks of radius r needs at least |M| / (π r²) samples.

**Proof.** Pick the nearest sample x_j: distance |x − x_j| ≤ r. Lipschitz gives the radiance bound. The camera functional C is an average with unit weight, so it cannot amplify the per-point bound. Each disk has area πr², so covering |M| needs at least |M|/(πr²) samples; a grid over a surface patch of area |M| achieves the same order with a constant factor above 1. ∎

**Consequence 7.** With an exact bake, the method converges to the exact image as ε → 0, and the error is deterministic; there is no Monte Carlo variance. In practice the bake itself has deterministic quadrature error (our prototypes use low-discrepancy samples), a separate error term not bounded here. In the general theory the directional radiance may also be truncated (for example to SH order k, adding an O(bandwidth tail) term that shrinks with k). Our prototypes do not implement SH: they store either one RGB value per light (diffuse) or octahedral directional maps (first mirror/glass prototype).

**Consequence 8 (the floor of this method, as a model claim).** If the field is stored uncompressed and each view may need any of its S coefficients, a renderer that reads the field from sequential memory has to move Ω(S) words per view, and write Ω(P) pixel words. Under sequential bandwidth BW:

  T_view ≥ Ω((S + P) / BW).

By Theorem 4, S = O(|M|Λ²/ε²). This is a bandwidth model, not a proved lower bound for all possible renderers: a renderer that culls, caches or compresses the field can read fewer than S words per view. The floor is bandwidth over the field that is actually touched; it is moved from latency on random probes to streaming over a known-size field.

---

## 6. Comparing the two floors

| | Search core (Theorem 2) | VTF core (Theorems 3, 4) |
|---|---|---|
| Unit of work | one ray search | one surfel or one pixel |
| Access pattern | dependent random loads | sequential scans, fixed bucket passes |
| Cost per view | Ω(P K log_B N) I/Os at latency L (independent per-query searches) | O((S + P)/B) I/Os at bandwidth BW (bounded splat footprint, uncompressed field) |
| Error | stochastic, O(1/√K) | deterministic, O(Λ r) |
| Noise | intrinsic to estimator | none; replaced by resolution ε |
| Offline work | none | one bake of the transport field |
| Floor | latency × tree depth per ray | sequential bandwidth over S + P |
| Breaks when | never (it is the lower bound for its model) | geometry or lights change (re-bake) |

**Estimate (arithmetic, not a theorem).** Take P = 2·10⁶ pixels, K = 128 samples, log_B N = 4 levels with B = 64 bytes, L = 100 ns. Search core: 2·10⁶ · 128 · 4 · 100 ns ≈ 1.0·10² s, latency-bound. Take S = 2·10⁶ surfels at 64 bytes = 1.28·10⁸ bytes, BW = 5·10¹⁰ bytes/s. VTF view: 1.28·10⁸ / 5·10¹⁰ ≈ 2.6 ms plus pixel/tile work, call it tens of milliseconds. About four orders of magnitude under these inputs. Real constants will lower this. The estimate exists to show the shape: cost moves from P·K·log N dependent loads to S + P sequential words.

---

## 7. What the theory does and does not kill

**Killed from the view loop:** per-ray tree traversal (A3); per-ray triangle intersection (A2); per-sample transport recomputation (A4); sample-count noise (A5); divergence penalties in the view stage.

**Moved instead of killed:** memory. The field is larger than a BVH, and it must be streamed. LOD pyramids and quantization shrink bytes per surfel; the Ω(S + P) word floor remains for an uncompressed streamed field (Consequence 8 is a model claim, not a theorem for all renderers).

**Kept honestly:** offline bake cost (one-time or per lighting state); the requirement that geometry and materials stay static between views; extra error at sharp edges, hard shadows and mirror-like chains unless a reflective-path budget is added; dynamic rigid objects would need block transforms (not implemented), deforming ones need re-bake.

**Where the prototypes depart from the pure view stage:** the cake test in `vtf.cpp` uses the flat scan–sort–blend splat view. The Cornell validation view in `vtf.cpp` casts one primary visibility ray per 4x4 subpixel through the scene BVH and gathers baked surfels on the hit triangle. The donut renderer (`donut-video-1080p/vtf_donut_1080.cpp`) and the mirror/glass prototype (`vtf_ext.cpp`) also first cast a primary visibility ray per sample through a BVH to find the visible surface, then read surfels from a uniform grid; `vtf_ext.cpp` additionally casts exact mirror/glass rays at view time. Those views are hybrid renderers: fast in practice, but they contain per-pixel tree traversals and do not test Theorem 3's access pattern. The pure scan–sort–blend view is measured in the error-law and scaling tests and used for the cake view.

**Open problems, stated plainly:**
1. The general 3-dimensional batched ray-shooting problem in the I/O model is listed as open in the external-memory survey (Vitter). Our pure render stage avoids general ray shooting; the bake stage pays for it offline.
2. Constant factors of radix tile passes and depth buckets need measurement.
3. Directional truncation error near mirrors is not bounded by Theorem 4's Lipschitz bound alone; it needs a reflective-path budget. `vtf_ext.cpp` sidesteps this with exact rays, not with a better bound.
4. Whether the covering density in Theorem 4 is optimal for curved surfaces (better bases than piecewise constant exist, e.g. higher-order finite elements) is open.
5. The prototypes store one value per light (diffuse) or octahedral maps, not an SH vector. The SH form in Theorem 3 is the model, not an implemented data layout.

---

## 8. Falsifiable predictions and the first experiments

The theory is only useful if it can lose. These tests can prove it wrong:

1. **Scaling test.** View time grows linearly with S and P, and by Theorem 3 has no log N term. Measure S = 10⁵ to 10⁷, P fixed. A hidden log factor or latency cliff refutes Theorem 3 in practice.
2. **Bottleneck swap.** Measure memory stalls (cache misses per cycle, delivered bandwidth). Prediction: view stage is bandwidth-bound. If it is latency-bound, Consequence 6 failed in implementation.
3. **Quality law.** For a known smooth analytic scene (a sphere with a known radiance formula), image error should fall linearly with r (Theorem 4). A deviation refutes the constants or the chart assumption.
4. **Speed crossover.** Compare view time against a CPU path tracer (Embree-class) at matched error on the same machine, including the 2-CPU box. Report the constant, not just the asymptotics.
5. **Bake budget.** Measure the one-time bake. If the bake is so slow or the memory so large that 10 minutes of baked work cannot pay for 100 views, the method loses for interactive editing.

**Smallest prototype (as planned):** CPU only, no GPU. OBJ/glTF loader; area-weighted surfel sampler with budget S; bake by direct light plus a few bounces; scan–sort–blend view stage with fixed radix passes; compare against converged Cycles or a path tracer. What was built is narrower: `vtf.cpp` reads OBJ plus binary PPM (no glTF loader) and has fixed scene builders for the Cornell room and the cake; see sections 10 and 11.

---

## 9. Novelties: what is new here, and what we borrow

Borrowed and dated: rendering equation (Kajiya 1986), radiosity (Goral et al. 1984), surface splatting (Zwicker et al. 2001), precomputed radiance transfer (Sloan et al. 2002), cache-oblivious reordering (Moon et al. 2010), external-memory model (Aggarwal–Vitter 1988), I/O-area geometry bounds (Vitter survey), Gaussian splatting as a ray-free renderer (Kerbl et al. 2023).

Added here as one theory: the explicit factorization split of the view stage into a proved scan–sort–blend machine (Theorem 3), the deterministic convergence bound tying surfel count to error (Theorem 4), and the matching lower bound that explains why the search core cannot escape latency (Theorem 2). Together they say the bottleneck is not electricity or silicon; it is a choice of computational model. Changing the model changes the floor.

A renderer built to this paper does not become infinitely fast. Its view stage is designed to be **predictable, deterministic, free of dependent per-ray loads, and bound by streaming bandwidth**, and its approximation error is set by density. That design goal is not the same as a measurement: in our prototypes the bandwidth bound was not observed (the view stage stayed blend-bound), and the current mirror/glass and donut renderers are hybrids with primary rays.

---

## 10. Prototype validation I (C++17, 2 vCPU, diffuse Cornell room)

Working code: `vtf.cpp` (current code, `cornell_final.log`). One camera-independent bake, two cameras, diffuse Cornell room with an occluding box, 200x150 px. Field: 150,000 surfels, 48 bytes each (7.2 MB). Bake: 55.7 s at 256 samples per surfel, path depth 3. The view is a hybrid: exact primary visibility from one BVH ray per 4x4 subpixel, then a Gaussian gather of baked surfels on the hit triangle (no scan–sort–blend passes). Left: VTF. Right: 1024-spp path tracer. Top: main camera. Bottom: second camera, same field.

![VTF vs path tracer, two cameras](cornell_sheet.png)

| view | VTF view time | full-image RMSE vs 1024-spp PT | RMSE away from emitter edge |
|---|---|---|---|
| main camera | 215.8 ms | 0.0349 | 0.0213 |
| second camera | 217.3 ms | 0.0246 | 0.0218 |

CPU path tracer, same machine and scene (current code): 128 spp takes 5.432 s and reaches full RMSE 0.0257 (away from edge 0.0170); 64 spp takes 2.748 s and reaches full 0.0367 (away 0.0236); 32 spp takes 1.406 s and reaches away 0.0326; 16 spp takes 0.714 s and reaches full 0.0687 (away 0.0461). The hybrid 215.8 ms VTF view reaches away-from-edge RMSE 0.0213, between 64 and 128 spp (**about 17x faster per view**), and full RMSE 0.0349, between 64 and 128 spp (about 14x). The second-camera full image reaches 0.0246 at 217.3 ms, between 128 and 256 spp on the main camera (about 29x if that time is used as a proxy). The VTF mean is close to the path tracer (0.3916 vs 0.3871 on non-light pixels). Bake break-even against 128-spp PT is about 11 views; a 64-spp bake would take about 13.9 s if time scaled with samples (estimate, not run in this log) and would break even in about 6 views.

**What the tests confirmed (code and logs):**

- **Theorem 1 (factorization):** one field, two cameras, no light-transport work in the view loop.
- **Theorem 3 (cost model), on this implementation:** keys and sort are linear in S (41x and 51x for 40x S), independent of P; blend rises with P; no log N term measured. (S = 10,000 to 400,000, best of 5.)
- **Theorem 4 (convergence), on a smooth analytic field:** with Lambda = 0.3695, max error stays under Lambda * r at every density tested; max error falls from 0.00661 at r = 5.657 px to 0.00074 at r = 0.354 px. This test uses the normalized Gaussian splat path without the depth test (`blendMode 1`, sigma floor 0.9 px); it passes. The original alpha-blend kernel fails this test (error floor about 0.05) and was replaced. This tests the splat kernel on one smooth field, not the general bound near hard shadows.
- **Speed crossover:** about 17x per-view speedup at matched error away from the emitter edge (main camera), about 14x on its full image, and about 29x at matched full-image error on the second camera (no emitter edge in frame; PT time proxied from the main-camera convergence table), against a CPU path tracer on this diffuse scene with an occluder, with a hybrid exact-visibility plus surfel-gather view. These are the current-code numbers.

**What was not confirmed:**

- **Consequence 8 (bandwidth floor):** not measured. No hardware counters on this machine; at S = 400,000 the 320x240 view took 0.0948 s and touched 20,428,800 key/surf bytes, about 216 MB/s effective, well below sequential bandwidth. This implementation is still bound by blend arithmetic and scatter, not sequential bandwidth.
- **Caveats on scope:** this prototype is `vtf.cpp` (Cornell and cake). The Cornell view is a hybrid (exact visibility plus surfel gather); the cake view is the pure two-layer splat path. Donut and mirror/glass are hybrids (primary BVH rays plus surfel lookup). The pure scan–sort–blend stage is measured in the error-law and scaling tests and used for the cake view; the pure splat path was superseded for Cornell because hard edges and the box-top halo looked bad.
- **Memory:** 48 bytes per surfel is more than a BVH for this room. Compression was not tried.
- **Generality:** diffuse surfaces only. No glossy or mirror BRDF, no animation.

---

## 11. Prototype validation II (textured model, 400k surfels, 10 views)

Second test, rerun with the current code (`cakerun/vtf_640.log`, `cakerun/angles.log`): a detailed textured model, Poly Haven `strawberry_chocolate_cake` (CC0, 15,608 vertices, 27,054 triangles, 2k base-color texture), rendered at 640x480 on the same 2-vCPU machine. Diffuse only, one 0.5 m square emitter, no denoising, path depth 4 (up to three indirect diffuse bounces), 2x2 view supersampling, cake and ground composited as two layers.

One bake: 400,000 surfels (50% cake, 50% ground) covering the 27,054-triangle cake mesh plus the ground plane. Surfel records are still 48 bytes; the field is 19.2 MB. The bake took 45.1 s at 64 samples per surfel. The view stage took about 0.47 s per 640x480 frame (4.3 ms keys, 2.1 ms sort, 461 ms blend). Ten different camera angles from the same field took 5.06 s total, about 0.49 s per view, with no new bake.

![VTF vs Blender Cycles](cakerun/compare.png)

| metric (sRGB, full frame, vs Blender Cycles) | value |
|---|---|
| RMSE | 0.0623 |
| MAE | 0.0351 |
| PSNR | 24.11 dB |

Against the repo's own path tracer at 32 spp, RMSE is 0.0678 (13.5 s for that reference). The Blender reference image is the same 640x480 frame at 256 spp, 4 bounces; the earlier Blender timing on this machine was 42.1 s per frame and 382.5 MB peak RAM. VTF used 69.5 MB peak RAM in the old run (not re-measured). Bake plus one view is about 45.6 s, close to one Blender frame at 42.1 s; the difference appears on repeat views. The remaining visual gap is mostly tone and contrast differences in the dark red areas. The earlier first-pass run of this test (PSNR 17.89 dB) and the single-layer run (23.29 dB) are superseded by this run.

One field, ten camera angles around the cake, all 640x480, no re-bake:

![Ten angles from one field](cakerun/angles/sheet.png)

**What this adds:** the factorization and scan–sort–blend view stage also work for a 27k-triangle textured asset with 400k surfels and a 2048x2048 base-color texture; once baked, camera motion costs about 0.47 s per frame at 640x480 with 2x2 supersampling on 2 vCPUs. **What it does not add:** glossy transport, animated light or geometry, or a measured bandwidth floor.

---

## Status summary

| claim | status |
|---|---|
| Theorem 1, one bake serves all cameras | confirmed in code (Cornell two views, cake ten views, donut 120 frames) |
| Theorem 3, scan–sort–blend view cost | keys/sort linear in S (41x and 51x for 40x S), independent of P; blend scales with P (3.3x for 16x P); no log N in measurement; measured on `vtf.cpp` only |
| Theorem 4, deterministic error bound | passes on one smooth analytic field; steepens to 0.94 slope from 0.9-px kernel floor; fails near hard shadow edges in practice (not tested) |
| Speed crossover vs CPU path tracer | current code (hybrid view): about 17x (away from emitter edge, main camera), about 14x (full image, main camera), about 29x (full image, second camera, PT time proxied) per view on diffuse Cornell scene |
| Textured asset (640x480, 400k surfels, current code) | 45.1 s bake, 0.47 s per view (2x2 SS), PSNR 24.11 dB vs Blender Cycles, RMSE 0.0623; see REPORT.md and `cakerun/vtf_640.log` |
| Textured cake, 1080p, 1.8M surfels | 233.0 s bake, 3.20 s per view, PSNR 28.20 dB vs Blender Cycles (see REPORT.md) |
| Donut turntable, 1080p, 120 frames | 216 s bake, 10.7 s per frame, mean PSNR 34.27 dB vs Blender Cycles; hybrid view (primary rays), see REPORT.md |
| Consequence 8, bandwidth-bound view | not measured |
| Memory smaller than a BVH | false as implemented (48 B per surfel) |
| Glossy BRDF, animation | exact mirror/glass at view time in `vtf_ext.cpp` (hybrid); no rough glossy BRDF; animation needs re-bake |

The factorization and batched view stage work and are fast in the tested scenes. The remaining costs moved to the offline bake and to field size (48 B per surfel). A next theory should attack field compression and bake amortization, and must cover non-diffuse BRDFs and hard edges.
