// VTF prototype: View-Transport Factorization.
// CPU only. No GPU. C++17, single file.
// Bake: transport field on surfels (offline, ray tracing allowed).
// View: three sequential passes (keys, radix sort, blend). No BVH, no ray tests.
#include <bits/stdc++.h>
using namespace std;

struct V3 {
  float x = 0, y = 0, z = 0;
  V3() {}
  V3(float a, float b, float c) : x(a), y(b), z(c) {}
  V3 operator+(const V3& o) const { return V3(x + o.x, y + o.y, z + o.z); }
  V3 operator-(const V3& o) const { return V3(x - o.x, y - o.y, z - o.z); }
  V3 operator*(float s) const { return V3(x * s, y * s, z * s); }
  V3 operator*(const V3& o) const { return V3(x * o.x, y * o.y, z * o.z); }
  V3 operator/(float s) const { return V3(x / s, y / s, z / s); }
  V3& operator+=(const V3& o) { x += o.x; y += o.y; z += o.z; return *this; }
};
static inline float dot(V3 a, V3 b) { return a.x * b.x + a.y * b.y + a.z * b.z; }
static inline V3 cross(V3 a, V3 b) { return V3(a.y * b.z - a.z * b.y, a.z * b.x - a.x * b.z, a.x * b.y - a.y * b.x); }
static inline float len(V3 a) { return sqrtf(dot(a, a)); }
static inline V3 nrm(V3 a) { float l = len(a); return l > 1e-12f ? a / l : V3(0, 0, 1); }
static inline V3 vmin(V3 a, V3 b) { return V3(min(a.x, b.x), min(a.y, b.y), min(a.z, b.z)); }
static inline V3 vmax(V3 a, V3 b) { return V3(max(a.x, b.x), max(a.y, b.y), max(a.z, b.z)); }

struct RNG {
  uint64_t s;
  explicit RNG(uint64_t seed = 88172645463325252ull) : s(seed ? seed : 1) {}
  uint32_t next() { s ^= s << 13; s ^= s >> 7; s ^= s << 17; return (uint32_t)(s >> 16); }
  float f() { return (next() & 0xFFFFFF) * (1.0f / 16777216.0f); }
};

struct Ray { V3 o, d; };

struct Tri {
  V3 a, b, c, n;
  float area;
  void finish() { n = nrm(cross(b - a, c - a)); area = 0.5f * len(cross(b - a, c - a)); }
};

struct BVH {
  struct Node { V3 mn, mx; int left = -1, right = -1, start = 0, count = 0; };
  vector<Node> nodes;
  vector<int> order;
  const vector<Tri>* tris = nullptr;

  int buildRec(int l, int r) {
    Node nd;
    V3 mn(1e30f, 1e30f, 1e30f), mx(-1e30f, -1e30f, -1e30f);
    V3 cmn = mn, cmx = mx;
    for (int i = l; i < r; i++) {
      const Tri& t = (*tris)[order[i]];
      V3 tmn = vmin(t.a, vmin(t.b, t.c)), tmx = vmax(t.a, vmax(t.b, t.c));
      mn = vmin(mn, tmn); mx = vmax(mx, tmx);
      V3 c = (t.a + t.b + t.c) / 3.0f;
      cmn = vmin(cmn, c); cmx = vmax(cmx, c);
    }
    nd.mn = mn; nd.mx = mx;
    int ni = (int)nodes.size();
    nodes.push_back(nd);
    int cnt = r - l;
    if (cnt <= 4) { nodes[ni].start = l; nodes[ni].count = cnt; return ni; }
    V3 ext = cmx - cmn;
    int axis = (ext.x > ext.y && ext.x > ext.z) ? 0 : (ext.y > ext.z ? 1 : 2);
    int mid = (l + r) / 2;
    nth_element(order.begin() + l, order.begin() + mid, order.begin() + r, [&](int i, int j) {
      V3 ci = ((*tris)[i].a + (*tris)[i].b + (*tris)[i].c) / 3.0f;
      V3 cj = ((*tris)[j].a + (*tris)[j].b + (*tris)[j].c) / 3.0f;
      return (axis == 0 ? ci.x < cj.x : (axis == 1 ? ci.y < cj.y : ci.z < cj.z));
    });
    int L = buildRec(l, mid), R = buildRec(mid, r);
    nodes[ni].left = L; nodes[ni].right = R;
    return ni;
  }
  void build(const vector<Tri>& t) {
    tris = &t;
    nodes.clear(); order.resize(t.size());
    for (size_t i = 0; i < t.size(); i++) order[i] = (int)i;
    nodes.reserve(t.size() * 2);
    if (!t.empty()) buildRec(0, (int)t.size());
  }
  static inline bool slab(const Node& nd, const Ray& r, float tmax, float& t0) {
    float tn = 1e-4f, tf = tmax;
    for (int a = 0; a < 3; a++) {
      float o = a == 0 ? r.o.x : (a == 1 ? r.o.y : r.o.z);
      float d = a == 0 ? r.d.x : (a == 1 ? r.d.y : r.d.z);
      float mn = a == 0 ? nd.mn.x : (a == 1 ? nd.mn.y : nd.mn.z);
      float mx = a == 0 ? nd.mx.x : (a == 1 ? nd.mx.y : nd.mx.z);
      if (fabsf(d) < 1e-12f) { if (o < mn || o > mx) return false; continue; }
      float inv = 1.0f / d;
      float a1 = (mn - o) * inv, b1 = (mx - o) * inv;
      if (a1 > b1) swap(a1, b1);
      if (a1 > tn) tn = a1;
      if (b1 < tf) tf = b1;
      if (tn > tf) return false;
    }
    t0 = tn;
    return true;
  }
  static inline bool triHit(const Ray& r, const Tri& t, float tmax, float& tout) {
    V3 e1 = t.b - t.a, e2 = t.c - t.a;
    V3 p = cross(r.d, e2);
    float det = dot(e1, p);
    if (fabsf(det) < 1e-12f) return false;
    float inv = 1.0f / det;
    V3 s = r.o - t.a;
    float u = dot(s, p) * inv;
    if (u < -1e-6f || u > 1.000001f) return false;
    V3 q = cross(s, e1);
    float v = dot(r.d, q) * inv;
    if (v < -1e-6f || u + v > 1.000001f) return false;
    float tt = dot(e2, q) * inv;
    if (tt > 1e-4f && tt < tmax) { tout = tt; return true; }
    return false;
  }
  bool intersect(const Ray& r, float tmax, float& thit, int& ti) const {
    if (nodes.empty()) return false;
    int stack[64]; int sp = 0;
    stack[sp++] = 0;
    bool any = false;
    float best = tmax;
    while (sp) {
      const Node& nd = nodes[stack[--sp]];
      float t0;
      if (!slab(nd, r, best, t0)) continue;
      if (nd.count > 0) {
        for (int i = 0; i < nd.count; i++) {
          int id = order[nd.start + i];
          float tt;
          if (triHit(r, (*tris)[id], best, tt)) { best = tt; thit = tt; ti = id; any = true; }
        }
      } else {
        float tl, tr;
        bool hl = slab(nodes[nd.left], r, best, tl), hr = slab(nodes[nd.right], r, best, tr);
        if (hl && hr) { if (tl < tr) { stack[sp++] = nd.right; stack[sp++] = nd.left; } else { stack[sp++] = nd.left; stack[sp++] = nd.right; } }
        else if (hl) stack[sp++] = nd.left;
        else if (hr) stack[sp++] = nd.right;
      }
    }
    return any;
  }
};

struct Tex {
  int w = 0, h = 0;
  vector<unsigned char> rgb;
  vector<float> lin;
  bool loadPPM(const string& path) {
    ifstream f(path, ios::binary); if (!f) return false;
    string magic; f >> magic; if (magic != "P6") return false;
    auto nextTok = [&]() { string t; f >> t; while (!t.empty() && t[0] == '#') { getline(f, t); f >> t; } return t; };
    w = stoi(nextTok()); h = stoi(nextTok()); int maxv = stoi(nextTok());
    f.get();
    rgb.resize((size_t)w * h * 3);
    f.read((char*)rgb.data(), (streamsize)rgb.size());
    lin.resize((size_t)w * h * 3);
    for (size_t i = 0; i < rgb.size(); i++) {
      float s = rgb[i] / 255.0f;
      lin[i] = s <= 0.04045f ? s / 12.92f : powf((s + 0.055f) / 1.055f, 2.4f);
    }
    return (bool)f;
  }
  inline float chan(int x, int y, int c) const {
    x = ((x % w) + w) % w; y = max(0, min(h - 1, y));
    return lin[((size_t)y * w + x) * 3 + c];
  }
  V3 sample(float u, float v) const {
    u = u - floorf(u); v = v - floorf(v);
    float fx = u * w - 0.5f, fy = (1.0f - v) * h - 0.5f;
    int x0 = (int)floorf(fx), y0 = (int)floorf(fy);
    float tx = fx - x0, ty = fy - y0;
    V3 o;
    for (int c = 0; c < 3; c++) {
      float a = chan(x0, y0, c) * (1 - tx) + chan(x0 + 1, y0, c) * tx;
      float b = chan(x0, y0 + 1, c) * (1 - tx) + chan(x0 + 1, y0 + 1, c) * tx;
      float r = a * (1 - ty) + b * ty;
      if (c == 0) o.x = r; else if (c == 1) o.y = r; else o.z = r;
    }
    return o;
  }
};

static float radicalInverse(int k, int base);
struct Scene {
  vector<Tri> tris;
  vector<char> isLight;
  vector<int> lightTris;
  V3 Le{8, 8, 8};
  float albedo = 0.8f;
  bool useTriAlbedo = false;
  vector<V3> triAlbedo;
  vector<array<float, 6>> triUV;
  vector<char> triTextured;
  const Tex* tex = nullptr;
  int bakeBounces = 2;
  vector<float> triSampleWeight;
  vector<float> triSurfelR;
  vector<char> triGround;
  BVH bvh;
  float totalArea = 0;
  float lightArea = 0;
  vector<float> cum; // cumulative light-free area for sampling
  vector<int> sampleTris;

  void finalize() {
    bvh.build(tris);
    lightArea = 0; for (size_t i = 0; i < tris.size(); i++) if (isLight[i]) lightArea += tris[i].area;
    if (triSampleWeight.size() != tris.size()) triSampleWeight.resize(tris.size(), 1.0f);
    if (triSurfelR.size() != tris.size()) triSurfelR.resize(tris.size(), 0.0f);
    if (triGround.size() != tris.size()) triGround.resize(tris.size(), 0);
    cum.clear(); sampleTris.clear(); totalArea = 0;
    for (size_t i = 0; i < tris.size(); i++) {
      if (!isLight[i]) { totalArea += tris[i].area * triSampleWeight[i]; cum.push_back(totalArea); sampleTris.push_back((int)i); }
    }
  }
  void addQuad(V3 p0, V3 p1, V3 p2, V3 p3, bool light) {
    Tri t1{p0, p1, p2}; t1.finish(); Tri t2{p0, p2, p3}; t2.finish();
    tris.push_back(t1); tris.push_back(t2);
    isLight.push_back(light ? 1 : 0); isLight.push_back(light ? 1 : 0);
    for (int k = 0; k < 2; k++) {
      triAlbedo.push_back(V3(albedo, albedo, albedo));
      triUV.push_back({0, 0, 0, 0, 0, 0});
      triTextured.push_back(0);
      triSampleWeight.push_back(1.0f);
      triSurfelR.push_back(0.0f);
    }
    if (light) { lightTris.push_back((int)tris.size() - 2); lightTris.push_back((int)tris.size() - 1); }
  }
  V3 albedoAt(int ti, V3 p) const {
    if (!useTriAlbedo) return V3(albedo, albedo, albedo);
    if (tex && ti < (int)triTextured.size() && triTextured[ti]) {
      const Tri& t = tris[ti];
      V3 v0 = t.b - t.a, v1 = t.c - t.a, v2 = p - t.a;
      float d00 = dot(v0, v0), d01 = dot(v0, v1), d11 = dot(v1, v1), d20 = dot(v2, v0), d21 = dot(v2, v1);
      float den = d00 * d11 - d01 * d01;
      float v = 0, w = 0;
      if (fabsf(den) > 1e-20f) { v = (d11 * d20 - d01 * d21) / den; w = (d00 * d21 - d01 * d20) / den; }
      float u0 = 1 - v - w;
      const auto& uv = triUV[ti];
      float uu = u0 * uv[0] + v * uv[2] + w * uv[4];
      float vv = u0 * uv[1] + v * uv[3] + w * uv[5];
      return tex->sample(uu, vv);
    }
    if (ti < (int)triAlbedo.size()) return triAlbedo[ti];
    return V3(albedo, albedo, albedo);
  }
  V3 traceRadiance(Ray r, int maxBounce, RNG& rng, bool primary = false, int k = -1, const float* hs = nullptr) const {
    auto frac = [](float x) { return x - floorf(x); };
    V3 L(0, 0, 0), thr(1, 1, 1);
    for (int b = 0; b < maxBounce; b++) {
      float t; int ti;
      if (!bvh.intersect(r, 1e30f, t, ti)) break;
      const Tri& tr = tris[ti];
      V3 p = r.o + r.d * t;
      if (isLight[ti]) { if (b == 0 && primary) L += thr * Le; break; } // bounces: NEE already counted
      V3 n = tr.n;
      if (dot(n, r.d) > 0) n = n * -1.0f;
      V3 alb = albedoAt(ti, p);
      // next-event estimation on area light (low-discrepancy quad samples when k >= 0)
      if (!lightTris.empty()) {
        V3 lp; float cosL;
        bool quad = lightTris.size() == 2 && k >= 0;
        if (quad) {
          const Tri& t0 = tris[lightTris[0]]; const Tri& t2 = tris[lightTris[1]];
          float u = radicalInverse(k + 1 + 17 * b, 2), v = radicalInverse(k + 1 + 17 * b, 3);
          if (hs) { u = frac(u + hs[0]); v = frac(v + hs[1]); }
          lp = t0.a + (t0.b - t0.a) * u + (t2.c - t0.a) * v;
        } else {
          int li = lightTris[rng.next() % lightTris.size()];
          const Tri& lt = tris[li];
          float u = rng.f(), v = rng.f();
          if (u + v > 1) { u = 1 - u; v = 1 - v; }
          lp = lt.a + (lt.b - lt.a) * u + (lt.c - lt.a) * v;
        }
        V3 ld = lp - p;
        float d2 = dot(ld, ld), dist = sqrtf(d2);
        if (d2 < 1e-8f) continue;
        V3 ldir = ld / max(dist, 1e-6f);
        float cosP = dot(n, ldir);
        cosL = fabsf(dot(tris[lightTris[0]].n, ldir));
        if (cosP > 0 && cosL > 0) {
          Ray sr{p + n * 1e-3f, ldir};
          float st; int sti;
          bool blocked = bvh.intersect(sr, dist - 1e-3f, st, sti);
          if (!blocked || isLight[sti]) {
            float g = (cosP * cosL * lightArea) / d2;
            L += (thr * alb) * (Le * (g / 3.14159265f));
          }
        }
      }
      // cosine-weighted bounce
      float u1 = k >= 0 ? radicalInverse(k + 1 + 31 * b, 5) : rng.f();
      float u2 = k >= 0 ? radicalInverse(k + 1 + 31 * b, 7) : rng.f();
      if (k >= 0 && hs) { u1 = frac(u1 + hs[2]); u2 = frac(u2 + hs[3]); }
      float r2 = sqrtf(u1), phi = 6.2831853f * u2;
      float lx = r2 * cosf(phi), ly = r2 * sinf(phi), lz = sqrtf(max(0.0f, 1 - u1));
      V3 w = n;
      V3 a = fabsf(w.x) > 0.9f ? V3(0, 1, 0) : V3(1, 0, 0);
      V3 uu = nrm(cross(a, w)), vv = cross(w, uu);
      V3 dir = nrm(uu * lx + vv * ly + w * lz);
      thr = thr * alb;
      r = Ray{p + n * 1e-3f, dir};
    }
    return L;
  }
};

static void buildCornell(Scene& s) {
  s.bakeBounces = 3;
  // room interior [0,1]^3, open towards +z camera. Quad order defines inward normals.
  V3 p000(0, 0, 0), p100(1, 0, 0), p110(1, 1, 0), p010(0, 1, 0);
  V3 p001(0, 0, 1), p101(1, 0, 1), p111(1, 1, 1), p011(0, 1, 1);
  s.addQuad(p000, p001, p101, p100, false); // floor (y=0), normal +y
  s.addQuad(p000, p010, p011, p001, false); // left (x=0), normal +x
  s.addQuad(p100, p101, p111, p110, false); // right (x=1), normal -x
  s.addQuad(p000, p100, p110, p010, false); // back (z=0), normal +z
  // ceiling (y=1) with a hole for the light, x,z in [0.3,0.7], normal -y
  auto ceilQ = [&](float ax, float bx, float az, float bz) {
    s.addQuad(V3(ax, 1.0f, bz), V3(ax, 1.0f, az), V3(bx, 1.0f, az), V3(bx, 1.0f, bz), false);
  };
  ceilQ(0.0f, 1.0f, 0.0f, 0.3f);
  ceilQ(0.0f, 1.0f, 0.7f, 1.0f);
  ceilQ(0.0f, 0.3f, 0.3f, 0.7f);
  ceilQ(0.7f, 1.0f, 0.3f, 0.7f);
  // light quad flush with the ceiling, x,z in [0.3,0.7], normal -y
  s.addQuad(V3(0.3f, 1.0f, 0.7f), V3(0.3f, 1.0f, 0.3f), V3(0.7f, 1.0f, 0.3f), V3(0.7f, 1.0f, 0.7f), true);
  // occluding box, diffuse, faces outward: x in [0.25,0.45], y in [0,0.35], z in [0.25,0.5]
  float x0 = 0.25f, x1 = 0.45f, y0 = 0.0f, y1 = 0.35f, z0 = 0.25f, z1 = 0.5f;
  s.addQuad(V3(x0, y1, z0), V3(x0, y1, z1), V3(x1, y1, z1), V3(x1, y1, z0), false); // top +y
  s.addQuad(V3(x0, y0, z1), V3(x1, y0, z1), V3(x1, y1, z1), V3(x0, y1, z1), false); // front +z
  s.addQuad(V3(x0, y0, z0), V3(x0, y0, z1), V3(x0, y1, z1), V3(x0, y1, z0), false); // left -x
  s.addQuad(V3(x1, y0, z1), V3(x1, y0, z0), V3(x1, y1, z0), V3(x1, y1, z1), false); // right +x
  s.addQuad(V3(x1, y0, z0), V3(x0, y0, z0), V3(x0, y1, z0), V3(x1, y1, z0), false); // back -z
  s.finalize();
}

struct Surfel {
  float px, py, pz;
  float nx, ny, nz;
  float r;
  float pad;
  float lr, lg, lb;
  float pad2;
};
static_assert(sizeof(Surfel) == 48, "surfel record size");

struct Field {
  vector<Surfel> s;
  float nominalR = 0;
  float maxR = 0;
  vector<Tri> eTris;   // analytic emitter polygons (direct view, rasterized in the view stage)
  V3 Le{0, 0, 0};
};

static float radicalInverse(int k, int base) {
  float f = 1.0f, r = 0.0f;
  while (k > 0) { f /= base; r += f * (k % base); k /= base; }
  return r;
}
static Field bakeCornell(const Scene& sc, int S, int spp, uint32_t seed) {
  Field f; int groundK = 0;
  f.s.resize(S);
  RNG rng(seed);
  f.nominalR = sqrtf(2.0f * sc.totalArea / (3.14159265f * S));
  f.eTris.clear();
  for (int ti : sc.lightTris) f.eTris.push_back(sc.tris[ti]);
  f.Le = sc.Le;
  bool hasGround = false;
  for (char g : sc.triGround) if (g) { hasGround = true; break; }
  vector<V3> pos(S), nor(S); vector<int> owner(S);
  vector<array<float,4>> hsStore(S);
  if (hasGround) {
    int groundK = 0;
    for (int i = 0; i < S; i++) {
      float a = rng.f() * sc.totalArea;
      int lo = 0, hi = (int)sc.cum.size() - 1;
      while (lo < hi) { int mid = (lo + hi) / 2; if (sc.cum[mid] < a) lo = mid + 1; else hi = mid; }
      int triId = sc.sampleTris[lo];
      const Tri& t = sc.tris[triId];
      float u = rng.f(), v = rng.f();
      if (u + v > 1) { u = 1 - u; v = 1 - v; }
      V3 p = t.a + (t.b - t.a) * u + (t.c - t.a) * v;
      V3 pn = t.n;
      if (triId < (int)sc.triGround.size() && sc.triGround[triId]) {
        float hu = radicalInverse(groundK, 2), hv = radicalInverse(groundK, 3); groundK++;
        p = V3(-3.0f + 6.0f * hu, -3.0f + 6.0f * hv, 0.0f);
        pn = V3(0, 0, 1);
      }
      pos[i] = p; nor[i] = pn; owner[i] = triId;
      hsStore[i] = {rng.f(), rng.f(), rng.f(), rng.f()};
    }
  } else {
    vector<int> triCount(sc.tris.size(), 0);
    {
      vector<pair<double,int>> rem;
      int used = 0;
      for (int ti : sc.sampleTris) {
        double a = (double)sc.tris[ti].area * sc.triSampleWeight[ti];
        double exact = S * a / sc.totalArea;
        int n = (int)floor(exact);
        triCount[ti] = n; used += n;
        rem.push_back({exact - n, ti});
      }
      sort(rem.begin(), rem.end(), [](const pair<double,int>& x, const pair<double,int>& y) { return x.first > y.first; });
      for (size_t k = 0; used < S && k < rem.size(); k++) { triCount[rem[k].second]++; used++; }
      for (size_t k = 0; used < S; k = (k + 1) % rem.size()) { triCount[rem[k].second]++; used++; }
    }
    int i = 0;
    auto frac0 = [](float x) { return x - floorf(x); };
    for (int ti : sc.sampleTris) {
      int n = triCount[ti];
      const Tri& t = sc.tris[ti];
      float ru = rng.f(), rv = rng.f();
      for (int k = 0; k < n; k++, i++) {
        float u = frac0(radicalInverse(k + 1, 2) + ru), v = frac0(radicalInverse(k + 1, 3) + rv);
        if (u + v > 1) { u = 1 - u; v = 1 - v; }
        pos[i] = t.a + (t.b - t.a) * u + (t.c - t.a) * v;
        nor[i] = t.n; owner[i] = ti;
      }
    }
  }
  for (int i = 0; i < S; i++) {
    const int triId = owner[i];
    const V3 p = pos[i];
    const V3 pn = nor[i];
    float hs[4];
    if (hasGround) { for (int h = 0; h < 4; h++) hs[h] = hsStore[i][h]; }
    else { hs[0] = rng.f(); hs[1] = rng.f(); hs[2] = rng.f(); hs[3] = rng.f(); }
    auto frac = [](float x) { return x - floorf(x); };
    V3 acc(0, 0, 0);
    for (int k = 0; k < spp; k++) {
      V3 n = pn;
      // direct light at the surfel itself (next-event estimation, low variance)
      if (!sc.lightTris.empty()) {
        const Tri& lt = sc.tris[sc.lightTris[0]];
        V3 lp;
        if (sc.lightTris.size() == 2) {
          const Tri& t2 = sc.tris[sc.lightTris[1]];
          float lu = frac(radicalInverse(k + 1, 2) + hs[0]), lv = frac(radicalInverse(k + 1, 3) + hs[1]);
          lp = lt.a + (lt.b - lt.a) * lu + (t2.c - lt.a) * lv;
        } else {
          int li = sc.lightTris[rng.next() % sc.lightTris.size()];
          const Tri& lt2 = sc.tris[li];
          float lu = rng.f(), lv = rng.f();
          if (lu + lv > 1) { lu = 1 - lu; lv = 1 - lv; }
          lp = lt2.a + (lt2.b - lt2.a) * lu + (lt2.c - lt2.a) * lv;
        }
        V3 ld = lp - p;
        float d2 = dot(ld, ld), dist = sqrtf(d2);
        if (d2 > 1e-8f) {
          V3 ldir = ld / max(dist, 1e-6f);
          float cosP = dot(n, ldir), cosL = fabsf(dot(lt.n, ldir));
          if (cosP > 0 && cosL > 0) {
            Ray sr{p + n * 1e-3f, ldir};
            float st; int sti;
            bool blocked = sc.bvh.intersect(sr, dist - 1e-3f, st, sti);
            if (!blocked || sc.isLight[sti]) {
              float g = (cosP * cosL * sc.lightArea) / d2;
              acc += sc.Le * (g / 3.14159265f);
            }
          }
        }
      }
      // cosine sample around the normal, low-discrepancy when k is given
      float u1 = frac(radicalInverse(k + 1, 5) + hs[2]), u2 = frac(radicalInverse(k + 1, 7) + hs[3]);
      float r2 = sqrtf(u1), phi = 6.2831853f * u2;
      float lx = r2 * cosf(phi), ly = r2 * sinf(phi), lz = sqrtf(max(0.0f, 1 - u1));
      V3 a3 = fabsf(n.x) > 0.9f ? V3(0, 1, 0) : V3(1, 0, 0);
      V3 uu = nrm(cross(a3, n)), vv = cross(n, uu);
      V3 dir = nrm(uu * lx + vv * ly + n * lz);
      acc += sc.traceRadiance(Ray{p + n * 1e-3f, dir}, sc.bakeBounces, rng, false, k, hs);
    }
    V3 alb = sc.albedoAt(triId, p);
    V3 L(alb.x * acc.x / (float)spp, alb.y * acc.y / (float)spp, alb.z * acc.z / (float)spp);
    Surfel& q = f.s[i];
    q.px = p.x; q.py = p.y; q.pz = p.z;
    q.nx = pn.x; q.ny = pn.y; q.nz = pn.z;
    q.r = sc.triSurfelR[triId] > 0 ? sc.triSurfelR[triId] : f.nominalR; q.pad = (triId < (int)sc.triGround.size() && sc.triGround[triId]) ? 1.0f : 0.0f;
    q.lr = L.x; q.lg = L.y; q.lb = L.z; q.pad2 = (float)triId;
    f.maxR = max(f.maxR, q.r);
  }
  // variance reduction: average each surfel with same-kind neighbours within 2.2*r, per radius group
  {
    vector<float> radii;
    for (int i = 0; i < S; i++) radii.push_back(f.s[i].r);
    sort(radii.begin(), radii.end());
    radii.erase(unique(radii.begin(), radii.end(), [](float a, float b) { return fabsf(a - b) < 1e-12f; }), radii.end());
    for (float r : radii) {
      vector<int> ids;
      for (int i = 0; i < S; i++) if (fabsf(f.s[i].r - r) < 1e-12f) ids.push_back(i);
      float cell = max(2.2f * r, 1e-5f);
      float rad = 2.2f * r, rad2 = rad * rad;
      auto key = [&](int x, int y, int z) -> uint64_t { return ((uint64_t)(x + 100000) * 200003ull + (uint64_t)(y + 100000)) * 200003ull + (uint64_t)(z + 100000); };
      unordered_map<uint64_t, vector<int>> grid;
      for (int i : ids) {
        const Surfel& q = f.s[i];
        grid[key((int)floorf(q.px / cell), (int)floorf(q.py / cell), (int)floorf(q.pz / cell))].push_back(i);
      }
      int iters = (radii.size() == 1) ? 16 : ((r > 3.0f * radii.front()) ? 32 : 2);
      for (int it = 0; it < iters; it++) {
        vector<Surfel> nf = f.s;
        for (int i : ids) {
          const Surfel& q = f.s[i];
          int cx = (int)floorf(q.px / cell), cy = (int)floorf(q.py / cell), cz = (int)floorf(q.pz / cell);
          float rr = 0, gg = 0, bb = 0; int cnt = 0;
          for (int dx = -1; dx <= 1; dx++) for (int dy = -1; dy <= 1; dy++) for (int dz = -1; dz <= 1; dz++) {
            auto got = grid.find(key(cx + dx, cy + dy, cz + dz));
            if (got == grid.end()) continue;
            for (int j : got->second) {
              float ex = f.s[j].px - q.px, ey = f.s[j].py - q.py, ez = f.s[j].pz - q.pz;
              float d2 = ex * ex + ey * ey + ez * ez;
              if (d2 > rad2) continue;
              if (radii.size() == 1 && f.s[j].nx * q.nx + f.s[j].ny * q.ny + f.s[j].nz * q.nz < 0.95f) continue;
              rr += f.s[j].lr; gg += f.s[j].lg; bb += f.s[j].lb; cnt++;
            }
          }
          if (cnt > 0) { nf[i].lr = rr / cnt; nf[i].lg = gg / cnt; nf[i].lb = bb / cnt; }
        }
        f.s.swap(nf);
      }
    }
  }
  return f;
}

struct Cam {
  V3 pos, right, up, fwd;
  float f;       // focal in pixels (perspective)
  float scale;   // pixels per world unit (ortho)
  bool ortho = false;
};

static V3 makeCam(V3 pos, V3 target, V3 upHint, float fovDeg, int H, Cam& c) {
  c.pos = pos;
  c.fwd = nrm(target - pos);
  c.right = nrm(cross(c.fwd, upHint));
  c.up = cross(c.right, c.fwd);
  c.f = (H * 0.5f) / tanf(fovDeg * 0.5f * 3.14159265f / 180.0f);
  c.ortho = false;
  return c.fwd;
}

struct Timings { double tKeys = 0, tSort = 0, tBlend = 0, total = 0; };

static void radixSort(vector<uint32_t>& keys, vector<uint32_t>& idx, vector<uint32_t>& tk, vector<uint32_t>& ti) {
  size_t n = keys.size();
  for (int shift = 0; shift < 32; shift += 8) {
    size_t cnt[256] = {0};
    for (size_t i = 0; i < n; i++) cnt[(keys[i] >> shift) & 255]++;
    size_t pos[256]; size_t sum = 0;
    for (int b = 0; b < 256; b++) { pos[b] = sum; sum += cnt[b]; }
    for (size_t i = 0; i < n; i++) {
      uint32_t b = (keys[i] >> shift) & 255;
      tk[pos[b]] = keys[i]; ti[pos[b]] = idx[i]; pos[b]++;
    }
    keys.swap(tk); idx.swap(ti);
  }
}

static const int TILE = 16;

static void renderVTF(const Field& f, const Cam& cam, int W, int H, vector<float>& out, Timings& tm, float sigmaScale = 0.75f, int blendMode = 2, vector<float>* outCov = nullptr, bool tight = false) {
  const int S = (int)f.s.size();
  const int TX = (W + TILE - 1) / TILE, TY = (H + TILE - 1) / TILE;
  struct Screen { float sx, sy, pr; };
  vector<Screen> scr(S);
  vector<uint32_t> keys(S), idx(S), tk(S), ti(S);
  auto t0 = chrono::steady_clock::now();

  // PASS 1: keys. Sequential read of the field.
  float zmin = 1e30f, zmax = -1e30f;
  vector<float> depth(S);
  for (int i = 0; i < S; i++) {
    const Surfel& q = f.s[i];
    // backface cull: the view stage only draws surfaces that face the camera
    if (q.nx * (cam.pos.x - q.px) + q.ny * (cam.pos.y - q.py) + q.nz * (cam.pos.z - q.pz) <= 0.0f) {
      scr[i] = {1e30f, 1e30f, 0}; keys[i] = 0xFFFFFFFDu; depth[i] = 0; continue;
    }
    V3 d(q.px - cam.pos.x, q.py - cam.pos.y, q.pz - cam.pos.z);
    float sx, sy, pr, z;
    if (cam.ortho) {
      float x = dot(d, cam.right), y = dot(d, cam.up);
      sx = W * 0.5f + cam.scale * x; sy = H * 0.5f - cam.scale * y;
      pr = q.r * cam.scale; z = dot(d, cam.fwd);
    } else {
      float x = dot(d, cam.right), y = dot(d, cam.up), zz = dot(d, cam.fwd);
      if (zz < 0.05f) { scr[i] = {1e30f, 1e30f, 0}; keys[i] = 0xFFFFFFFFu; depth[i] = 0; continue; }
      sx = W * 0.5f + cam.f * x / zz; sy = H * 0.5f - cam.f * y / zz; pr = q.r * cam.f / zz; z = len(d);
    }
    scr[i] = {sx, sy, pr}; depth[i] = z;
    zmin = min(zmin, z); zmax = max(zmax, z);
  }
  float zr = max(1e-6f, zmax - zmin);
  for (int i = 0; i < S; i++) {
    Screen& sc = scr[i];
    if (sc.sx > 1e29f) { keys[i] = 0xFFFFFFFFu; idx[i] = i; continue; }
    float m = sc.pr + 3.0f;
    if (sc.sx + m < 0 || sc.sx - m >= W || sc.sy + m < 0 || sc.sy - m >= H) { keys[i] = 0xFFFFFFFEu; idx[i] = i; continue; }
    int tx = max(0, min(TX - 1, (int)(sc.sx) / TILE));
    int ty = max(0, min(TY - 1, (int)(sc.sy) / TILE));
    uint32_t tile = (uint32_t)(ty * TX + tx) & 0xFFFFu;
    uint32_t dq = (uint32_t)max(0, min(65535, (int)((depth[i] - zmin) / zr * 65535.0f)));
    keys[i] = (dq << 16) | tile; idx[i] = i;
  }
  tm.tKeys = chrono::duration<double>(chrono::steady_clock::now() - t0).count();

  // PASS 2: radix sort on (tile, depth) key. Fixed 4 passes of 8 bits.
  auto t1 = chrono::steady_clock::now();
  radixSort(keys, idx, tk, ti);
  tm.tSort = chrono::duration<double>(chrono::steady_clock::now() - t1).count();

  // PASS 3: blend in sorted order.
  auto t2 = chrono::steady_clock::now();
  const int P = W * H;
  bool dbg = getenv("VTF_DEBUG") != nullptr; long nFirst[2] = {0,0}, nSkipDiff = 0, nSkipZ = 0;
  vector<float> rgb(3 * P, 0.0f), alpha(P, 0.0f), wsum(P, 0.0f);
  vector<float> zref(P, 1e30f), ztolSame(P, 0.0f), ztolDiff(P, 0.0f);
  vector<float> nrefx(P, 0.0f), nrefy(P, 0.0f), nrefz(P, 0.0f);
  vector<unsigned char> pflag(P, 0), pset(P, 0);
  if (blendMode == 1) { alpha.assign(P, 0.0f); }
  for (int k = 0; k < S; k++) {
    uint32_t key = keys[k];
    if (key >= 0xFFFFFFFEu) continue;
    int i = (int)idx[k];
    const Surfel& q = f.s[i];
    const Screen& sc = scr[i];
    float sigma = max(sc.pr * sigmaScale, blendMode == 2 ? (tight ? 0.45f : 0.65f) : 0.9f);
    float inv2s2 = 1.0f / (2.0f * sigma * sigma);
    float reach = (tight ? 2.8f : 4.0f) * sigma;
    int x0 = max(0, (int)floorf(sc.sx - reach)), x1 = min(W - 1, (int)ceilf(sc.sx + reach));
    int y0 = max(0, (int)floorf(sc.sy - reach)), y1 = min(H - 1, (int)ceilf(sc.sy + reach));
    for (int y = y0; y <= y1; y++) {
      float dy = (y + 0.5f) - sc.sy;
      for (int x = x0; x <= x1; x++) {
        float dx = (x + 0.5f) - sc.sx;
        float d2 = dx * dx + dy * dy;
        float w = expf(-d2 * inv2s2);
        if (w < (tight ? 0.02f : (blendMode == 2 ? (q.r < 0.002f ? 0.02f : 0.0005f) : 0.004f))) continue;
        int p = y * W + x;
        if (blendMode == 1) {
          rgb[3 * p] += w * q.lr; rgb[3 * p + 1] += w * q.lg; rgb[3 * p + 2] += w * q.lb;
          wsum[p] += w;
        } else if (blendMode == 2) {
          float z = depth[i];
          if (!pset[p]) {
            pset[p] = 1; zref[p] = z;
            ztolSame[p] = (tight ? 2.5f : 8.0f) * q.r + (tight ? 0.002f : 0.003f) * z + 0.0002f;   // same surface: average neighbours
            ztolDiff[p] = (tight ? 0.35f : 1.0f) * q.r + (tight ? 0.0005f : 0.0008f) * z + 0.0002f;   // different surface: keep the nearest
            nrefx[p] = q.nx; nrefy[p] = q.ny; nrefz[p] = q.nz;
          } else {
            float nd = nrefx[p] * q.nx + nrefy[p] * q.ny + nrefz[p] * q.nz;
            float ztol = nd > 0.85f ? ztolSame[p] : ztolDiff[p];
            if (z > zref[p] + ztol) { nSkipZ++; continue; }
          }
          rgb[3 * p] += w * q.lr; rgb[3 * p + 1] += w * q.lg; rgb[3 * p + 2] += w * q.lb;
          wsum[p] += w;
        } else {
          float a = 1.0f - alpha[p];
          if (a < 0.002f) continue;
          float wa = a * w;
          rgb[3 * p] += wa * q.lr; rgb[3 * p + 1] += wa * q.lg; rgb[3 * p + 2] += wa * q.lb;
          alpha[p] = min(1.0f, alpha[p] + wa);
        }
      }
    }
  }
  if (blendMode == 1) {
    for (int p = 0; p < P; p++) if (wsum[p] > 1e-8f) { rgb[3*p] /= wsum[p]; rgb[3*p+1] /= wsum[p]; rgb[3*p+2] /= wsum[p]; }
  } else if (blendMode == 2) {
    // normalise the surfel layer
    if (dbg) { long zc = 0; for (int p = 0; p < P; p++) if (wsum[p] <= 1e-8f) { zc++; if (zc < 8) fprintf(stderr, "uncovered %d,%d\n", p % W, p / W); } fprintf(stderr, "total uncovered %ld of %d\n", zc, P); }
    for (int p = 0; p < P; p++) {
      if (wsum[p] > 1e-8f) { rgb[3*p] /= wsum[p]; rgb[3*p+1] /= wsum[p]; rgb[3*p+2] /= wsum[p]; }
      else { rgb[3*p] = rgb[3*p+1] = rgb[3*p+2] = 0.0f; }
    }
    // analytic emitter polygons: project, supersample 4x4, depth-test against the surfel layer, composite
    for (const Tri& tr : f.eTris) {
      V3 vp[3] = {tr.a, tr.b, tr.c};
      float sx[3], sy[3], zf[3];
      bool ok = true;
      for (int k = 0; k < 3; k++) {
        V3 d = vp[k] - cam.pos;
        float x = dot(d, cam.right), y = dot(d, cam.up), z = dot(d, cam.fwd);
        if (z < 0.05f) { ok = false; break; }
        sx[k] = W * 0.5f + cam.f * x / z; sy[k] = H * 0.5f - cam.f * y / z; zf[k] = z;
      }
      if (!ok) continue;
      float den = (sy[1] - sy[2]) * (sx[0] - sx[2]) + (sx[2] - sx[1]) * (sy[0] - sy[2]);
      if (fabsf(den) < 1e-9f) continue;
      int x0 = max(0, (int)floorf(min(sx[0], min(sx[1], sx[2]))));
      int x1 = min(W - 1, (int)ceilf(max(sx[0], max(sx[1], sx[2]))));
      int y0 = max(0, (int)floorf(min(sy[0], min(sy[1], sy[2]))));
      int y1 = min(H - 1, (int)ceilf(max(sy[0], max(sy[1], sy[2]))));
      const int SS = 4;
      for (int y = y0; y <= y1; y++) for (int x = x0; x <= x1; x++) {
        int inside = 0;
        for (int j = 0; j < SS; j++) for (int i = 0; i < SS; i++) {
          float px = x + (i + 0.5f) / SS, py = y + (j + 0.5f) / SS;
          float l0 = ((sy[1] - sy[2]) * (px - sx[2]) + (sx[2] - sx[1]) * (py - sy[2])) / den;
          float l1 = ((sy[2] - sy[0]) * (px - sx[2]) + (sx[0] - sx[2]) * (py - sy[2])) / den;
          float l2 = 1.0f - l0 - l1;
          if (l0 < -1e-5f || l1 < -1e-5f || l2 < -1e-5f) continue;
          float iz = l0 / zf[0] + l1 / zf[1] + l2 / zf[2];
          if (iz <= 1e-9f) continue;
          float zfp = 1.0f / iz;
          float xc = (px - W * 0.5f) / cam.f, yc = -(py - H * 0.5f) / cam.f;
          float t = zfp * sqrtf(1.0f + xc * xc + yc * yc);
          int p = y * W + x;
          if (pset[p]) {
            float ztol = 0.02f * zref[p] + 0.01f;
            if (t > zref[p] + ztol) continue; // emitter hidden behind surfel surface
          }
          inside++;
        }
        if (inside > 0) {
          float a = (float)inside / (SS * SS);
          int p = y * W + x;
          rgb[3*p] = a * f.Le.x + (1 - a) * rgb[3*p];
          rgb[3*p+1] = a * f.Le.y + (1 - a) * rgb[3*p+1];
          rgb[3*p+2] = a * f.Le.z + (1 - a) * rgb[3*p+2];
        }
      }
    }
  }
  if (outCov) {
    outCov->assign(P, 0.0f);
    for (int p = 0; p < P; p++) outCov->at(p) = min(1.0f, wsum[p]);
  }
  out.swap(rgb);
  tm.tBlend = chrono::duration<double>(chrono::steady_clock::now() - t2).count();
  tm.total = chrono::duration<double>(chrono::steady_clock::now() - t0).count();
}

static void renderVTFAnti(const Field& f, const Cam& cam, int W, int H, vector<float>& out, Timings& tm, int SS = 4) {
  if (SS <= 1) { renderVTF(f, cam, W, H, out, tm, 0.6f, 2, nullptr, true); return; }
  auto t0 = chrono::steady_clock::now();
  Cam hc = cam;
  if (hc.ortho) hc.scale *= SS; else hc.f *= SS;
  vector<float> hi; Timings th;
  renderVTF(f, hc, W * SS, H * SS, hi, th, 0.6f, 2, nullptr, true);
  out.assign(3 * W * H, 0.0f);
  float inv = 1.0f / (float)(SS * SS);
  for (int y = 0; y < H; y++) for (int x = 0; x < W; x++) {
    float a[3] = {0, 0, 0};
    for (int dy = 0; dy < SS; dy++) for (int dx = 0; dx < SS; dx++) {
      int p = (y * SS + dy) * (W * SS) + (x * SS + dx);
      a[0] += hi[3 * p]; a[1] += hi[3 * p + 1]; a[2] += hi[3 * p + 2];
    }
    int p = y * W + x;
    out[3 * p] = a[0] * inv; out[3 * p + 1] = a[1] * inv; out[3 * p + 2] = a[2] * inv;
  }
  tm = th;
  tm.total = chrono::duration<double>(chrono::steady_clock::now() - t0).count();
  tm.tBlend = max(0.0, tm.total - tm.tKeys - tm.tSort);
}

// Cornell validation view: exact primary visibility (BVH ray) chooses the surface,
// then the baked surfels on that triangle are blended by a compact Gaussian gather.
static void renderCornellGather(const Scene& sc, const Field& f, const Cam& cam, int W, int H, vector<float>& out, Timings& tm, int SS = 4) {
  auto t0 = chrono::steady_clock::now();
  const int S = (int)f.s.size();
  const int NT = (int)sc.tris.size();
  float r = f.nominalR;
  float cell = max(2.2f * r, 1e-5f);
  auto key = [&](int tri, int x, int y, int z) -> uint64_t {
    return ((((uint64_t)tri * 4096ull + (uint64_t)(x + 1024)) * 2048ull + (uint64_t)(y + 1024)) * 2048ull + (uint64_t)(z + 1024));
  };
  unordered_map<uint64_t, vector<int>> grid;
  grid.reserve(S * 2);
  vector<int> triOf(S, -1);
  for (int i = 0; i < S; i++) {
    int ti = (int)(f.s[i].pad2 + 0.5f);
    if (ti < 0 || ti >= NT) ti = 0;
    triOf[i] = ti;
    const Surfel& q = f.s[i];
    grid[key(ti, (int)floorf(q.px / cell), (int)floorf(q.py / cell), (int)floorf(q.pz / cell))].push_back(i);
  }
  vector<float> rgb(W * H * SS * SS * 3, 0.0f);
  float sig = 1.2f * r, inv2s2 = 1.0f / (2.0f * sig * sig);
  float rcut = 2.8f * sig, rcut2 = rcut * rcut;
  for (int y = 0; y < H * SS; y++) for (int x = 0; x < W * SS; x++) {
    float px = (x + 0.5f) / SS, py = (y + 0.5f) / SS;
    float cx = (px - W * 0.5f) / cam.f, cy = -(py - H * 0.5f) / cam.f;
    V3 dir = nrm(cam.fwd + cam.right * cx + cam.up * cy);
    Ray ray{cam.pos, dir};
    float t; int ti;
    V3 L(0, 0, 0);
    if (sc.bvh.intersect(ray, 1e30f, t, ti)) {
      if (sc.isLight[ti]) L = sc.Le;
      else {
        V3 p = ray.o + ray.d * t;
        int ix = (int)floorf(p.x / cell), iy = (int)floorf(p.y / cell), iz = (int)floorf(p.z / cell);
        float wsum = 0, rr = 0, gg = 0, bb = 0;
        for (int dx = -1; dx <= 1; dx++) for (int dy = -1; dy <= 1; dy++) for (int dz = -1; dz <= 1; dz++) {
          auto got = grid.find(key(ti, ix + dx, iy + dy, iz + dz));
          if (got == grid.end()) continue;
          for (int j : got->second) {
            const Surfel& q = f.s[j];
            if (triOf[j] != ti) continue;
            float ex = q.px - p.x, ey = q.py - p.y, ez = q.pz - p.z;
            float d2 = ex * ex + ey * ey + ez * ez;
            if (d2 > rcut2) continue;
            float w = expf(-d2 * inv2s2);
            wsum += w; rr += w * q.lr; gg += w * q.lg; bb += w * q.lb;
          }
        }
        if (wsum > 1e-8f) L = V3(rr / wsum, gg / wsum, bb / wsum);
      }
    }
    int p = (y * W * SS + x) * 3;
    rgb[p] = L.x; rgb[p + 1] = L.y; rgb[p + 2] = L.z;
  }
  out.assign(3 * W * H, 0.0f);
  float inv = 1.0f / (float)(SS * SS);
  for (int y = 0; y < H; y++) for (int x = 0; x < W; x++) {
    float a[3] = {0, 0, 0};
    for (int sy = 0; sy < SS; sy++) for (int sx = 0; sx < SS; sx++) {
      int p = ((y * SS + sy) * W * SS + (x * SS + sx)) * 3;
      a[0] += rgb[p]; a[1] += rgb[p + 1]; a[2] += rgb[p + 2];
    }
    int p = (y * W + x) * 3;
    out[p] = a[0] * inv; out[p + 1] = a[1] * inv; out[p + 2] = a[2] * inv;
  }
  tm = Timings{};
  tm.total = chrono::duration<double>(chrono::steady_clock::now() - t0).count();
  tm.tBlend = tm.total;
}

static void savePPM(const string& path, const vector<float>& img, int W, int H) {
  ofstream f(path, ios::binary);
  f << "P6\n" << W << " " << H << "\n255\n";
  for (int i = 0; i < W * H; i++) {
    for (int c = 0; c < 3; c++) {
      // Standard sRGB display transform, same as the Blender reference (Standard view).
      float v = max(0.0f, min(1.0f, img[3 * i + c]));
      v = v <= 0.0031308f ? v * 12.92f : 1.055f * powf(v, 1.0f / 2.4f) - 0.055f;
      f.put((char)(int)(v * 255.0f + 0.5f));
    }
  }
}

// Reference path tracer (perspective camera only)
static void renderPT(const Scene& sc, const Cam& cam, int W, int H, int spp, vector<float>& out, uint32_t seed) {
  out.assign(3 * W * H, 0.0f);
  RNG rng(seed);
  for (int y = 0; y < H; y++) {
    for (int x = 0; x < W; x++) {
      V3 acc(0, 0, 0);
      for (int s = 0; s < spp; s++) {
        float px = x + rng.f(), py = y + rng.f();
        float cx = (px - W * 0.5f) / cam.f, cy = -(py - H * 0.5f) / cam.f;
        V3 dir = nrm(cam.fwd + cam.right * cx + cam.up * cy);
        acc += sc.traceRadiance(Ray{cam.pos, dir}, 4, rng, true);
      }
      acc = acc / (float)spp;
      out[3 * (y * W + x)] = acc.x; out[3 * (y * W + x) + 1] = acc.y; out[3 * (y * W + x) + 2] = acc.z;
    }
  }
}

static double rmse(const vector<float>& a, const vector<float>& b) {
  double s = 0; size_t n = a.size();
  for (size_t i = 0; i < n; i++) { double d = a[i] - b[i]; s += d * d; }
  return sqrt(s / (double)n);
}
static double maxAbs(const vector<float>& a, const vector<float>& b) {
  double m = 0; for (size_t i = 0; i < a.size(); i++) m = max(m, (double)fabs(a[i] - b[i])); return m;
}

// ---------- Test 1: convergence law on a smooth planar patch ----------
static float patchL(float u, float v, int ch) {
  float base = 0.5f + 0.30f * sinf(2.1f * u) * cosf(1.7f * v) + 0.15f * sinf(4.3f * u + 1.1f * v);
  base = 0.62f + 0.25f * base;
  if (ch == 1) base = 0.62f + 0.25f * (0.5f + 0.30f * sinf(1.9f * u + 0.4f) * cosf(2.3f * v));
  if (ch == 2) base = 0.62f + 0.25f * (0.5f + 0.28f * sinf(2.4f * u - 0.7f) * cosf(1.5f * v + 0.3f));
  return base;
}

static int modeErrorLaw() {
  const int W = 256, H = 256;
  Cam cam;
  cam.pos = V3(0, 0, 1); cam.fwd = V3(0, 0, -1); cam.right = V3(1, 0, 0); cam.up = V3(0, 1, 0);
  cam.ortho = true; cam.scale = W / 2.0f; cam.f = 1;
  vector<float> ref(3 * W * H);
  for (int y = 0; y < H; y++) for (int x = 0; x < W; x++) {
    float u = -1.0f + (x + 0.5f) * (2.0f / W), v = 1.0f - (y + 0.5f) * (2.0f / H);
    for (int c = 0; c < 3; c++) ref[3 * (y * W + x) + c] = patchL(u, v, c);
  }
  // numeric Lipschitz bound of the vector field (max Euclidean gradient norm over channels)
  float Lam = 0;
  for (int i = 0; i <= 400; i++) for (int j = 0; j <= 400; j++) {
    float u = -1 + 2.0f * i / 400, v = -1 + 2.0f * j / 400; float e = 1e-3f;
    float g = 0;
    for (int c = 0; c < 3; c++) {
      float du = (patchL(u + e, v, c) - patchL(u - e, v, c)) / (2 * e);
      float dv = (patchL(u, v + e, c) - patchL(u, v - e, c)) / (2 * e);
      g += du * du + dv * dv;
    }
    Lam = max(Lam, sqrtf(g));
  }
  printf("# error_law W=%d H=%d Lambda=%.4f\n", W, H, Lam);
  printf("m,S,r_px,rmse,maxerr,Lambda_r\n");
  double prevR = 0, prevE = 0; int have = 0; double sumSlope = 0; int ns = 0;
  for (int m : {32, 64, 128, 256, 512}) {
    int S = m * m;
    float h = 2.0f / m;
    float r = h / sqrtf(2.0f);
    Field f; f.s.resize(S); f.nominalR = r;
    for (int j = 0; j < m; j++) for (int i = 0; i < m; i++) {
      float u = -1.0f + h * (i + 0.5f), v = -1.0f + h * (j + 0.5f);
      Surfel& q = f.s[j * m + i];
      q.px = u; q.py = v; q.pz = 0; q.nx = 0; q.ny = 0; q.nz = 1; q.r = r;
      q.lr = patchL(u, v, 0); q.lg = patchL(u, v, 1); q.lb = patchL(u, v, 2);
    }
    vector<float> img; Timings tm;
    renderVTF(f, cam, W, H, img, tm, 0.75f, 1);
    double e = rmse(img, ref), mx = maxAbs(img, ref);
    printf("%d,%d,%.3f,%.5f,%.5f,%.5f\n", m, S, r * cam.scale, e, mx, (double)Lam * r);
    if (have) { double sl = log(e / prevE) / log(r / prevR); sumSlope += sl; ns++; }
    prevR = r; prevE = e; have = 1;
    if (m <= 256) savePPM("out_patch_" + to_string(S) + ".ppm", img, W, H);
  }
  printf("mean_loglog_slope=%.3f\n", ns ? sumSlope / ns : 0.0);
  return 0;
}

// ---------- Test 2: scaling of the view stage with S ----------
static int modeScale(const string& path, int S, int W = 320, int H = 240) {
  // load field from disk
  ifstream in(path, ios::binary);
  if (!in) { fprintf(stderr, "no field %s\n", path.c_str()); return 1; }
  int n; in.read((char*)&n, sizeof(int));
  Field f; f.s.resize(n);
  in.read((char*)f.s.data(), (streamsize)n * sizeof(Surfel));
  int ne = 0; in.read((char*)&ne, sizeof(int));
  f.eTris.resize(ne); if (ne) in.read((char*)f.eTris.data(), (streamsize)ne * sizeof(Tri));
  in.read((char*)&f.Le, sizeof(V3));
  Cam cam;
  makeCam(V3(0.5f, 0.5f, 1.6f), V3(0.5f, 0.5f, 0.0f), V3(0, 1, 0), 55.0f, H, cam);
  vector<float> img; Timings tm;
  renderVTF(f, cam, W, H, img, tm);
  // repeat to get stable timings
  double best = 1e9, tk = 0, ts = 0, tb = 0;
  for (int it = 0; it < 5; it++) {
    Timings t; renderVTF(f, cam, W, H, img, t);
    if (t.total < best) { best = t.total; tk = t.tKeys; ts = t.tSort; tb = t.tBlend; }
  }
  printf("%d,%d,%.6f,%.6f,%.6f,%.6f,%.6f\n", S, W * H, tk, ts, tb, best, (double)S * sizeof(Surfel) + (double)W * H * 16);
  savePPM("out_scale_" + to_string(S) + ".ppm", img, W, H);
  return 0;
}

static int modeBake(const string& path, int S, int spp) {
  Scene sc; buildCornell(sc);
  auto t0 = chrono::steady_clock::now();
  Field f = bakeCornell(sc, S, spp, 12345);
  auto t1 = chrono::steady_clock::now();
  ofstream out(path, ios::binary);
  int n = (int)f.s.size(); out.write((char*)&n, sizeof(int));
  out.write((char*)f.s.data(), (streamsize)n * sizeof(Surfel));
  int ne = (int)f.eTris.size(); out.write((char*)&ne, sizeof(int));
  out.write((char*)f.eTris.data(), (streamsize)ne * sizeof(Tri));
  out.write((char*)&f.Le, sizeof(V3));
  fprintf(stderr, "bake S=%d spp=%d time=%.3fs bytes=%zu\n", S, spp, chrono::duration<double>(t1 - t0).count(), f.s.size() * sizeof(Surfel));
  return 0;
}

static int modeCornell(int S, int sppBake, int W, int H) {
  Scene sc; buildCornell(sc);
  auto t0 = chrono::steady_clock::now();
  Field f = bakeCornell(sc, S, sppBake, 12345);
  auto t1 = chrono::steady_clock::now();
  Cam cam;
  makeCam(V3(0.5f, 0.5f, 1.6f), V3(0.5f, 0.5f, 0.0f), V3(0, 1, 0), 55.0f, H, cam);
  vector<float> vimg; Timings tm;
  renderCornellGather(sc, f, cam, W, H, vimg, tm, 4);
  savePPM("cornell_vtf.ppm", vimg, W, H);
  fprintf(stderr, "bake=%.3fs view(keys=%.4f sort=%.4f blend=%.4f total=%.4f) S=%d\n",
          chrono::duration<double>(t1 - t0).count(), tm.tKeys, tm.tSort, tm.tBlend, tm.total, S);
  // reference path tracer
  auto t2 = chrono::steady_clock::now();
  vector<float> ref; renderPT(sc, cam, W, H, 1024, ref, 777);
  auto t3 = chrono::steady_clock::now();
  double tref = chrono::duration<double>(t3 - t2).count();
  savePPM("cornell_ref.ppm", ref, W, H);
  printf("# cornell W=%d H=%d S=%d surfels=%zu bakeSpp=%d bakeTime=%.3f vtfView=%.4f refSpp=1024 refTime=%.3f vtfVsRefRMSE=%.5f maxAbs=%.4f\n",
         W, H, S, f.s.size(), sppBake, chrono::duration<double>(t1 - t0).count(), tm.total, tref, rmse(vimg, ref), maxAbs(vimg, ref));
  { double mv=0, mr=0; int bad=0; double s2=0, my=0, ry=0; int n2=0; size_t npx = (size_t)W*H;
    for (size_t i=0;i<vimg.size();i++){ mv=max(mv,(double)vimg[i]); mr=max(mr,(double)ref[i]); if (fabs(vimg[i]-ref[i])>0.5) bad++; }
    for (size_t p=0;p<npx;p++){ if (ref[3*p]>1.0f) continue; for(int c=0;c<3;c++){ double d=vimg[3*p+c]-ref[3*p+c]; s2+=d*d; my+=vimg[3*p+c]; ry+=ref[3*p+c]; n2++; } }
    printf("# max_linear vtf=%.3f ref=%.3f pixels_over_0.5=%d nonlight_rmse=%.5f nonlight_mean_vtf=%.4f nonlight_mean_ref=%.4f\n", mv, mr, bad, sqrt(s2/n2), my/n2, ry/n2);
    { // rmse excluding light region dilated by 4 px
      vector<char> mask(npx, 0);
      for (size_t p=0;p<npx;p++) if (ref[3*p]>0.5f) mask[p]=1;
      vector<char> big = mask;
      for (int y=0;y<H;y++) for (int x=0;x<W;x++) if (mask[y*W+x]) {
        for (int dy=-4;dy<=4;dy++) for (int dx=-4;dx<=4;dx++) { int xx=x+dx, yy=y+dy; if (xx>=0&&xx<W&&yy>=0&&yy<H) big[yy*W+xx]=1; }
      }
      double e2=0; long cnt=0; int over=0;
      for (size_t p=0;p<npx;p++) { if (big[p]) continue; for(int c=0;c<3;c++){ double d=vimg[3*p+c]-ref[3*p+c]; e2+=d*d; cnt++; if (fabs(d)>0.05) over++; } }
      printf("# excluding_dilated_light rmse=%.5f channels_over_0.05=%d of %ld\n", sqrt(e2/cnt), over, cnt);
    }
    int pts[5][2] = {{80,60},{40,30},{120,90},{80,20},{80,100}};
    for (auto& pt : pts) { int p = pt[1]*W + pt[0]; printf("# px(%d,%d) vtf=%.4f ref=%.4f\n", pt[0], pt[1], vimg[3*p], ref[3*p]); }
    // PT convergence, full and away-from-emitter-band
    {
      vector<char> mask(npx, 0);
      for (size_t p=0;p<npx;p++) if (ref[3*p]>0.5f) mask[p]=1;
      vector<char> big = mask;
      for (int y=0;y<H;y++) for (int x=0;x<W;x++) if (mask[y*W+x]) for (int dy=-4;dy<=4;dy++) for (int dx=-4;dx<=4;dx++) { int xx=x+dx, yy=y+dy; if (xx>=0&&xx<W&&yy>=0&&yy<H) big[yy*W+xx]=1; }
      auto mrmse = [&](const vector<float>& im) {
        double e2=0; long cnt=0;
        for (size_t p=0;p<npx;p++) { if (big[p]) continue; for(int c=0;c<3;c++){ double d=im[3*p+c]-ref[3*p+c]; e2+=d*d; cnt++; } }
        return sqrt(e2/cnt);
      };
      printf("spp,time_s,rmse_full,rmse_away_edges\n");
      for (int spp : {1, 2, 4, 8, 16, 32, 64, 128, 256, 512}) {
        auto a2 = chrono::steady_clock::now();
        vector<float> pimg; renderPT(sc, cam, W, H, spp, pimg, 4242 + spp);
        auto b2 = chrono::steady_clock::now();
        printf("%d,%.4f,%.5f,%.5f\n", spp, chrono::duration<double>(b2 - a2).count(), rmse(pimg, ref), mrmse(pimg));
      }
    }
  }
  // second camera: same baked field, camera-independent transport
  {
    Cam cam2;
    makeCam(V3(0.18f, 0.62f, 1.32f), V3(0.48f, 0.42f, 0.15f), V3(0, 1, 0), 55.0f, H, cam2);
    vector<float> v2; Timings t2v;
    renderCornellGather(sc, f, cam2, W, H, v2, t2v, 4);
    double best = 1e9;
    for (int it = 0; it < 3; it++) { vector<float> tmp; Timings tt; renderCornellGather(sc, f, cam2, W, H, tmp, tt, 4); best = min(best, tt.total); }
    savePPM("cornell_vtf2.ppm", v2, W, H);
    auto a2 = chrono::steady_clock::now();
    vector<float> ref2; renderPT(sc, cam2, W, H, 1024, ref2, 778);
    auto b2 = chrono::steady_clock::now();
    savePPM("cornell_ref2.ppm", ref2, W, H);
    size_t npx = (size_t)W * H;
    vector<char> mask(npx, 0);
    for (size_t p=0;p<npx;p++) if (ref2[3*p]>0.5f) mask[p]=1;
    vector<char> big = mask;
    for (int y=0;y<H;y++) for (int x=0;x<W;x++) if (mask[y*W+x]) for (int dy=-4;dy<=4;dy++) for (int dx=-4;dx<=4;dx++) { int xx=x+dx, yy=y+dy; if (xx>=0&&xx<W&&yy>=0&&yy<H) big[yy*W+xx]=1; }
    double e2=0; long cnt=0;
    for (size_t p=0;p<npx;p++) { if (big[p]) continue; for(int c=0;c<3;c++){ double d=v2[3*p+c]-ref2[3*p+c]; e2+=d*d; cnt++; } }
    printf("# view2 VTF viewBest=%.4f fullRMSE=%.5f awayEdgesRMSE=%.5f refTime=%.3f\n", best, rmse(v2, ref2), sqrt(e2/cnt), chrono::duration<double>(b2 - a2).count());
  }
  return 0;
}


// ---------- OBJ / textured cake scene ----------
struct FV { int v = 0, vt = 0, vn = 0; };
static FV parseObjCorner(const string& tok) {
  FV c; int vals[3] = {0, 0, 0}; int n = 0; string cur;
  for (size_t i = 0; i <= tok.size(); i++) {
    if (i == tok.size() || tok[i] == '/') {
      if (!cur.empty()) { int val = atoi(cur.c_str()); if (val < 0) val = -val; vals[n] = val; }
      n++; cur.clear();
    } else cur.push_back(tok[i]);
  }
  c.v = vals[0] - 1; c.vt = vals[1] - 1; c.vn = vals[2] - 1;
  if (vals[1] == 0) c.vt = -1; if (vals[2] == 0) c.vn = -1;
  return c;
}
static void buildCakeScene(Scene& s, const string& objPath, const Tex* tex, int S) {
  s.useTriAlbedo = true; s.tex = tex;
  vector<V3> P, N; vector<pair<float, float>> UV;
  ifstream in(objPath); string line;
  while (getline(in, line)) {
    if (line.size() < 2) continue;
    if (line[0] == 'v' && line[1] == ' ') {
      float x, y, z; sscanf(line.c_str() + 2, "%f %f %f", &x, &y, &z); P.push_back(V3(x, y, z));
    } else if (line[0] == 'v' && line[1] == 't') {
      float u, v; sscanf(line.c_str() + 3, "%f %f", &u, &v); UV.push_back({u, v});
    } else if (line[0] == 'v' && line[1] == 'n') {
      float x, y, z; sscanf(line.c_str() + 3, "%f %f %f", &x, &y, &z); N.push_back(V3(x, y, z));
    } else if (line[0] == 'f' && line[1] == ' ') {
      vector<FV> f; string tok; istringstream iss(line.substr(2));
      while (iss >> tok) {
        FV c = parseObjCorner(tok);
        if (c.v >= 0 && c.v < (int)P.size()) f.push_back(c);
      }
      for (size_t k = 1; k + 1 < f.size(); k++) {
        FV q[3] = {f[0], f[k], f[k + 1]};
        V3 a = P[q[0].v], b = P[q[1].v], c = P[q[2].v];
        // orient with exported vertex normal if available
        V3 vn(0, 0, 0);
        for (int j = 0; j < 3; j++) if (q[j].vn >= 0 && q[j].vn < (int)N.size()) vn = vn + N[q[j].vn];
        V3 fn = nrm(cross(b - a, c - a));
        if (len(vn) > 1e-8f && dot(fn, vn) < 0) { swap(b, c); swap(q[1], q[2]); }
        Tri t{a, b, c}; t.finish();
        s.tris.push_back(t); s.isLight.push_back(0);
        auto getUV = [&](int j) -> pair<float, float> { return (q[j].vt >= 0 && q[j].vt < (int)UV.size()) ? UV[q[j].vt] : make_pair(0.0f, 0.0f); };
        auto u0 = getUV(0), u1 = getUV(1), u2 = getUV(2);
        s.triUV.push_back({u0.first, u0.second, u1.first, u1.second, u2.first, u2.second});
        s.triTextured.push_back(1);
        s.triSampleWeight.push_back(1.0f);
        s.triSurfelR.push_back(0.0f);
        // average albedo over triangle for bounce shading
        V3 alb(0, 0, 0);
        for (int j = 0; j < 3; j++) alb = alb + tex->sample((j == 0 ? u0.first : (j == 1 ? u1.first : u2.first)), (j == 0 ? u0.second : (j == 1 ? u1.second : u2.second)));
        s.triAlbedo.push_back(alb / 3.0f);
      }
    }
  }
  fprintf(stderr, "obj loaded: %zu verts, %zu uv, %zu tris\n", P.size(), UV.size(), s.tris.size());
  // ground: 6x6 at z=0, albedo 0.6
  float cakeArea = 0; for (size_t i = 0; i < s.tris.size(); i++) cakeArea += s.tris[i].area;
  size_t g0 = s.tris.size();
  s.addQuad(V3(-3, -3, 0), V3(3, -3, 0), V3(3, 3, 0), V3(-3, 3, 0), false);
  s.triGround.resize(s.tris.size(), 0);
  float groundArea = 0; for (size_t i = g0; i < s.tris.size(); i++) groundArea += s.tris[i].area;
  // 70% of the surfel budget goes to the cake, 30% to the ground
  float nCake = 0.50f * S, nGround = 0.50f * S;
  float rCake = sqrtf(2.0f * cakeArea / (3.14159265f * max(1.0f, nCake)));
  float rGround = sqrtf(2.0f * groundArea / (3.14159265f * max(1.0f, nGround)));
  float wGround = (nGround / max(1.0f, nCake)) * (cakeArea / max(1e-6f, groundArea));
  for (size_t i = 0; i < g0; i++) s.triSurfelR[i] = rCake;
  for (size_t i = g0; i < s.tris.size(); i++) {
    s.triAlbedo[i] = V3(0.6f, 0.6f, 0.6f);
    s.triSampleWeight[i] = wGround;
    s.triSurfelR[i] = rGround;
    if (i < s.triGround.size()) s.triGround[i] = 1;
  }
  fprintf(stderr, "cakeArea=%.4f groundArea=%.2f rCake=%.5f rGround=%.5f wGround=%.5f\n", cakeArea, groundArea, rCake, rGround, wGround);
  // emitter quad at z=0.8, facing -z, Le = 10
  size_t e0 = s.tris.size();
  s.addQuad(V3(-0.41f, -0.35f, 0.8f), V3(-0.41f, 0.15f, 0.8f), V3(0.09f, 0.15f, 0.8f), V3(0.09f, -0.35f, 0.8f), true);
  for (size_t i = e0; i < s.tris.size(); i++) s.triAlbedo[i] = V3(0, 0, 0);
  s.Le = V3(10, 10, 10);
  s.albedo = 0.6f;
  s.bakeBounces = 3;
  s.finalize();
}

static int argc_cake_pt_spp = 0;
static int outSS = 2; // supersampling for display output (set by VTF_SS)
static void boxDown(const vector<float>& src, int SW, int SH, int SS, vector<float>& dst, int W, int H) {
  dst.assign(3 * W * H, 0.0f);
  float inv = 1.0f / (float)(SS * SS);
  for (int y = 0; y < H; y++) for (int x = 0; x < W; x++) {
    float r = 0, g = 0, b = 0;
    for (int j = 0; j < SS; j++) for (int i = 0; i < SS; i++) {
      int p = (y * SS + j) * SW + (x * SS + i);
      r += src[3 * p]; g += src[3 * p + 1]; b += src[3 * p + 2];
    }
    int q = y * W + x;
    dst[3 * q] = r * inv; dst[3 * q + 1] = g * inv; dst[3 * q + 2] = b * inv;
  }
}
static void renderSS(const Field& f, const Cam& cam, int W, int H, vector<float>& img, Timings& tm) {
  int SS = max(1, outSS);
  bool split = false;
  for (const Surfel& q : f.s) if (q.pad > 0.5f) { split = true; break; }
  if (!split) {
    if (SS == 1) { renderVTF(f, cam, W, H, img, tm); return; }
    vector<float> hi; Timings th;
    Cam hc = cam; hc.f *= (float)SS;
    renderVTF(f, hc, W * SS, H * SS, hi, th);
    tm = th;
    boxDown(hi, W * SS, H * SS, SS, img, W, H);
    return;
  }
  // Two layers: large ground surfels are composited behind the fine cake
  // surfels, so their wide footprints cannot bleed over the cake silhouette.
  Field fg, fc;
  fg.eTris = f.eTris; fg.Le = f.Le; fc.eTris = f.eTris; fc.Le = f.Le;
  for (const Surfel& q : f.s) { if (q.pad > 0.5f) fg.s.push_back(q); else fc.s.push_back(q); }
  int IW = W * SS, IH = H * SS;
  Cam hc = cam; hc.f *= (float)SS;
  vector<float> g, c, cov; Timings tg, tc;
  renderVTF(fg, hc, IW, IH, g, tg, 0.75f);
  renderVTF(fc, hc, IW, IH, c, tc, 1.15f, 2, &cov);
  vector<float> hi(3 * (size_t)IW * IH);
  for (int p = 0; p < IW * IH; p++) {
    float a = cov[p] > 0.05f ? 1.0f : 0.0f;
    hi[3 * p] = a * c[3 * p] + (1 - a) * g[3 * p];
    hi[3 * p + 1] = a * c[3 * p + 1] + (1 - a) * g[3 * p + 1];
    hi[3 * p + 2] = a * c[3 * p + 2] + (1 - a) * g[3 * p + 2];
  }
  tm = tg;
  tm.tKeys += tc.tKeys; tm.tSort += tc.tSort; tm.tBlend += tc.tBlend; tm.total += tc.total;
  if (SS == 1) { img.swap(hi); return; }
  boxDown(hi, IW, IH, SS, img, W, H);
}
static int modeCake(int S, int sppBake, int W, int H) {
  Tex tex;
  if (!tex.loadPPM("cakerun/cake_diff.ppm")) { fprintf(stderr, "no texture cakerun/cake_diff.ppm\n"); return 1; }
  Scene sc; buildCakeScene(sc, "cakerun/cake.obj", &tex, S);
  auto t0 = chrono::steady_clock::now();
  Field f = bakeCornell(sc, S, sppBake, 12345);
  auto t1 = chrono::steady_clock::now();
  double bakeTime = chrono::duration<double>(t1 - t0).count();
  Cam cam;
  makeCam(V3(0.36f, -0.46f, 0.30f), V3(0.0f, 0.0f, 0.035f), V3(0, 0, 1), 35.0f, H, cam);
  vector<float> img; Timings tm;
  renderSS(f, cam, W, H, img, tm);
  double best = 1e9, tk = 0, ts = 0, tb = 0;
  for (int it = 0; it < 5; it++) {
    vector<float> tmp; Timings tt; renderSS(f, cam, W, H, tmp, tt);
    if (tt.total < best) { best = tt.total; tk = tt.tKeys; ts = tt.tSort; tb = tt.tBlend; img.swap(tmp); }
  }
  savePPM("cakerun/vtf_cake.ppm", img, W, H);
  {
    ofstream out("cakerun/cake_field.bin", ios::binary);
    int n = (int)f.s.size(); out.write((char*)&n, sizeof(int));
    out.write((char*)f.s.data(), (streamsize)n * sizeof(Surfel));
    int ne = (int)f.eTris.size(); out.write((char*)&ne, sizeof(int));
    out.write((char*)f.eTris.data(), (streamsize)ne * sizeof(Tri));
    out.write((char*)&f.Le, sizeof(V3));
  }
  printf("# cake W=%d H=%d SS=%d S=%d surfels=%zu bakeSpp=%d bakeTime=%.3f vtfViewBest=%.4f keys=%.4f sort=%.4f blend=%.4f fieldBytes=%zu tris=%zu\n",
         W, H, outSS, S, f.s.size(), sppBake, bakeTime, best, tk, ts, tb, f.s.size() * sizeof(Surfel), sc.tris.size());
  // own path tracer reference (optional)
  if (argc_cake_pt_spp > 0) {
    auto a = chrono::steady_clock::now();
    vector<float> ref; renderPT(sc, cam, W, H, argc_cake_pt_spp, ref, 999);
    auto b = chrono::steady_clock::now();
    savePPM("cakerun/pt_cake.ppm", ref, W, H);
    printf("# cakePT spp=%d time=%.3f rmse_vs_vtf=%.5f\n", argc_cake_pt_spp, chrono::duration<double>(b - a).count(), rmse(img, ref));
  }
  return 0;
}

static int modeCakeMain(int W, int H) {
  Field f;
  {
    ifstream in("cakerun/cake_field.bin", ios::binary);
    if (!in) { fprintf(stderr, "no cakerun/cake_field.bin\n"); return 1; }
    int n = 0; in.read((char*)&n, sizeof(int)); f.s.resize(n);
    in.read((char*)f.s.data(), (streamsize)n * sizeof(Surfel));
    int ne = 0; in.read((char*)&ne, sizeof(int)); f.eTris.resize(ne);
    in.read((char*)f.eTris.data(), (streamsize)ne * sizeof(Tri));
    in.read((char*)&f.Le, sizeof(V3));
    for (auto& q : f.s) f.maxR = max(f.maxR, q.r);
  }
  Cam cam;
  makeCam(V3(0.36f, -0.46f, 0.30f), V3(0.0f, 0.0f, 0.035f), V3(0, 0, 1), 35.0f, H, cam);
  vector<float> img; Timings tm;
  renderSS(f, cam, W, H, img, tm);
  savePPM("cakerun/vtf_cake.ppm", img, W, H);
  printf("# cakemain W=%d H=%d SS=%d view=%.4f keys=%.4f sort=%.4f blend=%.4f\n", W, H, outSS, tm.total, tm.tKeys, tm.tSort, tm.tBlend);
  return 0;
}

static int modeCakeViews(int W, int H) {
  ifstream in("cakerun/cake_field.bin", ios::binary);
  if (!in) { fprintf(stderr, "no cakerun/cake_field.bin\n"); return 1; }
  Field f;
  int n = 0; in.read((char*)&n, sizeof(int));
  if (!in || n <= 0) { fprintf(stderr, "bad field\n"); return 1; }
  f.s.resize(n);
  in.read((char*)f.s.data(), (streamsize)n * sizeof(Surfel));
  int ne = 0; in.read((char*)&ne, sizeof(int));
  f.eTris.resize(ne);
  in.read((char*)f.eTris.data(), (streamsize)ne * sizeof(Tri));
  in.read((char*)&f.Le, sizeof(V3));
  f.maxR = 0;
  for (auto& q : f.s) f.maxR = max(f.maxR, q.r);
  fprintf(stderr, "loaded %d surfels, %d emitter tris\n", n, ne);
  system("mkdir -p cakerun/angles");
  double tAll = 0, tBestSum = 0;
  for (int i = 0; i < 10; i++) {
    float ang = (-52.0f + 36.0f * i) * 3.14159265f / 180.0f;
    float rad = 0.584f, h = 0.30f;
    V3 pos(rad * cosf(ang), rad * sinf(ang), h);
    Cam cam;
    makeCam(pos, V3(0.0f, 0.0f, 0.035f), V3(0, 0, 1), 35.0f, H, cam);
    vector<float> img; Timings tm;
    auto a = chrono::steady_clock::now();
    renderSS(f, cam, W, H, img, tm);
    auto b = chrono::steady_clock::now();
    double t = chrono::duration<double>(b - a).count();
    tAll += t; tBestSum += tm.total;
    char path[256];
    snprintf(path, sizeof(path), "cakerun/angles/angle_%02d.ppm", i + 1);
    savePPM(path, img, W, H);
    printf("# angle %02d pos=(%.3f,%.3f,%.3f) view=%.4f keys=%.4f sort=%.4f blend=%.4f\n", i + 1, pos.x, pos.y, pos.z, tm.total, tm.tKeys, tm.tSort, tm.tBlend);
  }
  printf("# angles total=%.4f avgBest=%.4f\n", tAll, tBestSum / 10.0);
  return 0;
}

int main(int argc, char** argv) {
  if (argc < 2) { fprintf(stderr, "usage: vtf errorlaw | bake <file> <S> <spp> | scale <file> <S> | cornell <S> <sppBake> <W> <H>\n"); return 1; }
  string m = argv[1];
  if (getenv("VTF_SS")) outSS = max(1, atoi(getenv("VTF_SS")));
  if (m == "errorlaw") return modeErrorLaw();
  if (m == "bake") return modeBake(argv[2], atoi(argv[3]), atoi(argv[4]));
  if (m == "scale") { int w = argc > 5 ? atoi(argv[4]) : 320, h = argc > 5 ? atoi(argv[5]) : 240; return modeScale(argv[2], atoi(argv[3]), w, h); }
  if (m == "cornell") return modeCornell(atoi(argv[2]), atoi(argv[3]), atoi(argv[4]), atoi(argv[5]));
  if (m == "cake") { argc_cake_pt_spp = argc > 6 ? atoi(argv[6]) : 0; return modeCake(atoi(argv[2]), atoi(argv[3]), atoi(argv[4]), atoi(argv[5])); }
  if (m == "cakeviews") return modeCakeViews(atoi(argv[2]), atoi(argv[3]));
  if (m == "cakemain") return modeCakeMain(atoi(argv[2]), atoi(argv[3]));
  fprintf(stderr, "unknown mode\n");
  return 1;
}
