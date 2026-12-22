// VTF extension prototype: directional surfels (mirror, glass) and a linear
// light basis (animated light colour/intensity).
//
// Field: flat surfel array. Diffuse surfels store one RGB radiance per light.
// Mirror and glass surfels store an octahedral outgoing radiance map per light,
// so the view stage stays scan, sort and blend.
//
// Build: g++ -O3 -march=native -std=c++17 -o vtf_ext vtf_ext.cpp

#include <bits/stdc++.h>
using namespace std;

struct V3 {
  float x = 0, y = 0, z = 0;
  V3() {}
  V3(float a, float b, float c) : x(a), y(b), z(c) {}
  V3 operator+(V3 o) const { return V3(x + o.x, y + o.y, z + o.z); }
  V3 operator-(V3 o) const { return V3(x - o.x, y - o.y, z - o.z); }
  V3 operator*(float s) const { return V3(x * s, y * s, z * s); }
  V3 operator*(V3 o) const { return V3(x * o.x, y * o.y, z * o.z); }
  V3 operator/(float s) const { return V3(x / s, y / s, z / s); }
  V3& operator+=(V3 o) { x += o.x; y += o.y; z += o.z; return *this; }
};
static inline float dot(V3 a, V3 b) { return a.x * b.x + a.y * b.y + a.z * b.z; }
static inline V3 cross(V3 a, V3 b) { return V3(a.y * b.z - a.z * b.y, a.z * b.x - a.x * b.z, a.x * b.y - a.y * b.x); }
static inline float len(V3 a) { return sqrtf(dot(a, a)); }
static inline V3 nrm(V3 a) { float l = len(a); return l > 1e-12f ? a / l : V3(0, 0, 1); }
static inline V3 vmin(V3 a, V3 b) { return V3(min(a.x, b.x), min(a.y, b.y), min(a.z, b.z)); }
static inline V3 vmax(V3 a, V3 b) { return V3(max(a.x, b.x), max(a.y, b.y), max(a.z, b.z)); }

static float radicalInverse(int k, int base) {
  float f = 1.0f, r = 0.0f;
  while (k > 0) { f /= base; r += f * (k % base); k /= base; }
  return r;
}
static inline float fracf(float x) { return x - floorf(x); }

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
    Node nd; V3 mn(1e30f, 1e30f, 1e30f), mx(-1e30f, -1e30f, -1e30f), cmn = mn, cmx = mx;
    for (int i = l; i < r; i++) {
      const Tri& t = (*tris)[order[i]];
      mn = vmin(mn, vmin(t.a, vmin(t.b, t.c))); mx = vmax(mx, vmax(t.a, vmax(t.b, t.c)));
      V3 c = (t.a + t.b + t.c) / 3.0f; cmn = vmin(cmn, c); cmx = vmax(cmx, c);
    }
    nd.mn = mn; nd.mx = mx;
    int ni = (int)nodes.size(); nodes.push_back(nd);
    if (r - l <= 4) { nodes[ni].start = l; nodes[ni].count = r - l; return ni; }
    V3 ext = cmx - cmn;
    int axis = (ext.x > ext.y && ext.x > ext.z) ? 0 : (ext.y > ext.z ? 1 : 2);
    int mid = (l + r) / 2;
    nth_element(order.begin() + l, order.begin() + mid, order.begin() + r, [&](int i, int j) {
      V3 ci = ((*tris)[i].a + (*tris)[i].b + (*tris)[i].c) / 3.0f;
      V3 cj = ((*tris)[j].a + (*tris)[j].b + (*tris)[j].c) / 3.0f;
      return axis == 0 ? ci.x < cj.x : (axis == 1 ? ci.y < cj.y : ci.z < cj.z);
    });
    nodes[ni].left = buildRec(l, mid); nodes[ni].right = buildRec(mid, r);
    return ni;
  }
  void build(const vector<Tri>& t) {
    tris = &t; nodes.clear(); order.resize(t.size());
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
      float inv = 1.0f / d, a1 = (mn - o) * inv, b1 = (mx - o) * inv;
      if (a1 > b1) swap(a1, b1);
      if (a1 > tn) tn = a1; if (b1 < tf) tf = b1;
      if (tn > tf) return false;
    }
    t0 = tn; return true;
  }
  static inline bool triHit(const Ray& r, const Tri& t, float tmax, float& tout) {
    V3 e1 = t.b - t.a, e2 = t.c - t.a, p = cross(r.d, e2);
    float det = dot(e1, p);
    if (fabsf(det) < 1e-12f) return false;
    float inv = 1.0f / det; V3 s = r.o - t.a;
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
    int stack[64], sp = 0; stack[sp++] = 0;
    bool any = false; float best = tmax;
    while (sp) {
      const Node& nd = nodes[stack[--sp]];
      float t0; if (!slab(nd, r, best, t0)) continue;
      if (nd.count > 0) {
        for (int i = 0; i < nd.count; i++) {
          int id = order[nd.start + i]; float tt;
          if (triHit(r, (*tris)[id], best, tt)) { best = tt; thit = tt; ti = id; any = true; }
        }
      } else {
        float tl, tr;
        bool hl = slab(nodes[nd.left], r, best, tl), hr = slab(nodes[nd.right], r, best, tr);
        if (hl && hr) { if (tl < tr) { stack[sp++] = nd.right; stack[sp++] = nd.left; } else { stack[sp++] = nd.left; stack[sp++] = nd.right; } }
        else if (hl) stack[sp++] = nd.left; else if (hr) stack[sp++] = nd.right;
      }
    }
    return any;
  }
};

// ---------- octahedral direction map ----------
static inline void octEncode(V3 d, float& u, float& v) {
  float l1 = fabsf(d.x) + fabsf(d.y) + fabsf(d.z);
  if (l1 < 1e-12f) { u = 0.5f; v = 0.5f; return; }
  float x = d.x / l1, y = d.y / l1;
  if (d.z < 0) { float ox = x, oy = y; x = (1 - fabsf(oy)) * (ox >= 0 ? 1 : -1); y = (1 - fabsf(ox)) * (oy >= 0 ? 1 : -1); }
  u = 0.5f * (x + 1.0f); v = 0.5f * (y + 1.0f);
}
static inline V3 octDecode(float u, float v) {
  float x = 2.0f * u - 1.0f, y = 2.0f * v - 1.0f;
  float z = 1.0f - fabsf(x) - fabsf(y);
  if (z < 0) { float ox = x, oy = y; x = (1 - fabsf(oy)) * (ox >= 0 ? 1 : -1); y = (1 - fabsf(ox)) * (oy >= 0 ? 1 : -1); }
  return nrm(V3(x, y, z));
}
static inline void tangentBasis(V3 n, V3& t1, V3& t2) {
  V3 a = fabsf(n.z) > 0.9f ? V3(1, 0, 0) : V3(0, 0, 1);
  t1 = nrm(cross(a, n)); t2 = cross(n, t1);
}

static inline float fresnelDielectric(float cosi, float etaI, float etaT) {
  float sin2t = (etaI * etaI) / (etaT * etaT) * max(0.0f, 1.0f - cosi * cosi);
  if (sin2t >= 1.0f) return 1.0f;
  float cost = sqrtf(max(0.0f, 1.0f - sin2t));
  float rs = (etaI * cosi - etaT * cost) / (etaI * cosi + etaT * cost);
  float rp = (etaT * cosi - etaI * cost) / (etaT * cosi + etaI * cost);
  return 0.5f * (rs * rs + rp * rp);
}
static inline V3 reflectDir(V3 d, V3 n) { return d - n * (2.0f * dot(d, n)); }
// returns true if refracted ray exists
static inline bool refractDir(V3 d, V3 n, float cosi, float eta, float cosT, V3& out) {
  out = d * eta + n * (eta * cosi - cosT);
  return true;
}

struct Light { V3 p0, e1, e2, n; float area; V3 Le; };
struct Shifts { float a, b, c, d, e, f; };

struct XMat { V3 albedo; V3 refl; float ior; };
// material ids: 0 diffuse, 1 mirror, 2 glass

struct XScene {
  vector<Tri> geo;
  vector<int> mat;
  vector<V3> triAlbedo;
  vector<Light> lights;
  BVH bvh;

  void addTri(V3 a, V3 b, V3 c, int m, V3 albedo = V3(0.5f, 0.5f, 0.5f)) {
    Tri t{a, b, c}; t.finish();
    geo.push_back(t); mat.push_back(m); triAlbedo.push_back(albedo);
  }
  void addQuad(V3 a, V3 b, V3 c, V3 d, int m, V3 albedo = V3(0.5f, 0.5f, 0.5f)) {
    addTri(a, b, c, m, albedo); addTri(a, c, d, m, albedo);
  }
  void addBox(V3 c, V3 half, int m, V3 albedo) {
    V3 p[8];
    for (int i = 0; i < 8; i++) p[i] = V3(c.x + ((i & 1) ? half.x : -half.x), c.y + ((i & 2) ? half.y : -half.y), c.z + ((i & 4) ? half.z : -half.z));
    auto q = [&](int a, int b, int cc, int d) { addQuad(p[a], p[b], p[cc], p[d], m, albedo); };
    // bottom 0,1,3,2; top 4,6,7,5; front(-y) 0,4,5,1; back(+y) 2,3,7,6; left(-x) 0,2,6,4; right(+x) 1,5,7,3
    q(4, 5, 7, 6); // top +z
    q(0, 1, 5, 4); // -y
    q(3, 2, 6, 7); // +y
    q(2, 0, 4, 6); // -x
    q(1, 3, 7, 5); // +x
  }
  void addSphere(V3 c, float r, int m, int stacks = 24, int slices = 48) {
    auto P = [&](int i, int j) {
      float th = 3.14159265f * i / stacks, ph = 6.2831853f * j / slices;
      return c + V3(r * sinf(th) * cosf(ph), r * sinf(th) * sinf(ph), r * cosf(th));
    };
    for (int i = 0; i < stacks; i++) for (int j = 0; j < slices; j++) {
      V3 a = P(i, j), b = P(i + 1, j), d = P(i, j + 1), e = P(i + 1, j + 1);
      if (i > 0) {
        V3 n = cross(b - a, d - a);
        if (dot(n, a - c) < 0) addTri(a, d, b, m); else addTri(a, b, d, m);
      }
      if (i < stacks - 1) {
        V3 n = cross(e - d, b - d);
        if (dot(n, d - c) < 0) addTri(d, b, e, m); else addTri(d, e, b, m);
      }
    }
  }
  void addLight(V3 c, float sx, float sy, V3 Le) {
    Light L;
    L.p0 = V3(c.x - sx * 0.5f, c.y - sy * 0.5f, c.z);
    L.e1 = V3(sx, 0, 0); L.e2 = V3(0, sy, 0);
    L.n = V3(0, 0, -1); L.area = sx * sy; L.Le = Le;
    lights.push_back(L);
  }
  void finalize() { bvh.build(geo); }
  bool hit(V3 o, V3 d, float tmax, float& t, int& ti) const {
    return bvh.intersect(Ray{o, d}, tmax, t, ti);
  }
  bool occluded(V3 o, V3 d, float dist) const {
    float t; int ti;
    return hit(o, d, dist - 1e-4f, t, ti);
  }
  V3 sampleLight(int li, float u, float v) const { const Light& L = lights[li]; return L.p0 + L.e1 * u + L.e2 * v; }
};

// Low-discrepancy deterministic path integrator with ONE active light.
// insideGlass tracks whether the ray travels inside the glass object.
static V3 traceOneLight(const XScene& sc, V3 o, V3 d, int depth, int lightId, int sid,
                        bool insideGlass, const Shifts& sh, int bounce = 0) {
  if (depth <= 0) return V3(0, 0, 0);
  float t; int ti;
  if (!sc.hit(o, d, 1e30f, t, ti)) return V3(0, 0, 0);
  V3 p = o + d * t;
  const Tri& tr = sc.geo[ti];
  V3 ng = tr.n;
  int m = sc.mat[ti];
  if (m == 0) {
    V3 n = dot(d, ng) < 0 ? ng : ng * -1.0f;
    V3 alb = sc.triAlbedo[ti];
    // direct light: next-event estimation for lightId
    V3 Ldir(0, 0, 0);
    const Light& Lt = sc.lights[lightId];
    int q = sid + 13 * bounce;
    float u = fracf(radicalInverse(q + 1, 2) + sh.a);
    float v = fracf(radicalInverse(q + 1, 3) + sh.b);
    V3 lp = sc.sampleLight(lightId, u, v);
    V3 ld = lp - p; float d2 = dot(ld, ld), dist = sqrtf(d2);
    if (d2 > 1e-9f) {
      V3 ldir = ld / max(dist, 1e-6f);
      float cosP = dot(n, ldir), cosL = fabsf(dot(Lt.n, ldir));
      if (cosP > 0 && cosL > 0) {
        if (!sc.occluded(p + n * 1e-4f, ldir, dist)) {
          float g = cosP * cosL * Lt.area / d2;
          Ldir = alb * Lt.Le * (g / 3.14159265f);
        }
      }
    }
    // indirect: cosine-weighted bounce, low-discrepancy point
    float u1 = fracf(radicalInverse(q + 1, 5) + sh.c);
    float u2 = fracf(radicalInverse(q + 1, 7) + sh.d);
    float r2 = sqrtf(u1), phi = 6.2831853f * u2;
    float lx = r2 * cosf(phi), ly = r2 * sinf(phi), lz = sqrtf(max(0.0f, 1 - u1));
    V3 a = fabsf(n.z) > 0.9f ? V3(0, 1, 0) : V3(0, 0, 1);
    V3 uu = nrm(cross(a, n)), vv = cross(n, uu);
    V3 dir = nrm(uu * lx + vv * ly + n * lz);
    V3 Lind = traceOneLight(sc, p + n * 1e-4f, dir, depth - 1, lightId, sid, false, sh, bounce + 1);
    return Ldir + alb * Lind;
  } else if (m == 1) {
    V3 n = dot(d, ng) < 0 ? ng : ng * -1.0f;
    V3 r = reflectDir(d, n);
    return V3(0.9f, 0.9f, 0.9f) * traceOneLight(sc, p + n * 1e-4f, r, depth - 1, lightId, sid, insideGlass, sh, bounce + 1);
  } else { // glass, IOR 1.5
    V3 N = dot(d, ng) < 0 ? ng : ng * -1.0f;
    float cosi = max(0.0f, -dot(d, N));
    bool entering = !insideGlass;
    float etaI = entering ? 1.0f : 1.5f;
    float etaT = entering ? 1.5f : 1.0f;
    float F = fresnelDielectric(cosi, etaI, etaT);
    V3 dref = reflectDir(d, N);
    // one branch per sample (unbiased), chosen by a low-discrepancy number; keeps the path count linear
    float pick = fracf(radicalInverse(sid + 19 * bounce + 1, 11) + sh.e);
    if (pick < F) {
      return traceOneLight(sc, p + N * 1e-4f, dref, depth - 1, lightId, sid, insideGlass, sh, bounce + 1);
    }
    float eta = etaI / etaT;
    float sin2t = eta * eta * max(0.0f, 1.0f - cosi * cosi);
    if (sin2t >= 1.0f) {
      return traceOneLight(sc, p + N * 1e-4f, dref, depth - 1, lightId, sid, insideGlass, sh, bounce + 1);
    }
    float cosT = sqrtf(1.0f - sin2t);
    V3 dtr; refractDir(d, N, cosi, eta, cosT, dtr);
    return traceOneLight(sc, p - N * 1e-4f, dtr, depth - 1, lightId, sid, entering, sh, bounce + 1);
  }
}

static V3 cosineDir(V3 n, float u1, float u2) {
  float r2 = sqrtf(u1), phi = 6.2831853f * u2;
  float lx = r2 * cosf(phi), ly = r2 * sinf(phi), lz = sqrtf(max(0.0f, 1 - u1));
  V3 a = fabsf(n.z) > 0.9f ? V3(0, 1, 0) : V3(0, 0, 1);
  V3 uu = nrm(cross(a, n)), vv = cross(n, uu);
  return nrm(uu * lx + vv * ly + n * lz);
}

// Radiance leaving a mirror or glass surfel toward direction wo (world), one light.
static V3 leaveSpec(const XScene& sc, V3 p, V3 n, int m, V3 wo, int lightId, int sid,
                    const Shifts& sh, int samples) {
  V3 acc(0, 0, 0);
  for (int s = 0; s < samples; s++) {
    int q = sid * 4 + s;
    if (m == 1) {
      V3 dback = reflectDir(wo * -1.0f, n);
      acc += V3(0.9f, 0.9f, 0.9f) * traceOneLight(sc, p + n * 1e-4f, dback, 5, lightId, q, false, sh, 0);
    } else {
      // observer ray travels along -wo and arrives from outside the glass
      float cosi = max(0.0f, dot(wo, n));
      float F = fresnelDielectric(cosi, 1.0f, 1.5f);
      V3 dback = reflectDir(wo * -1.0f, n);
      V3 Lrefl = traceOneLight(sc, p + n * 1e-4f, dback, 5, lightId, q, false, sh, 0);
      acc += Lrefl * F;
      float eta = 1.0f / 1.5f;
      float sin2t = eta * eta * max(0.0f, 1.0f - cosi * cosi);
      if (sin2t < 1.0f) {
        float cosT = sqrtf(1.0f - sin2t);
        V3 dtr; refractDir(wo * -1.0f, n, cosi, eta, cosT, dtr);
        V3 Ltr = traceOneLight(sc, p - n * 1e-4f, dtr, 5, lightId, q, true, sh, 0);
        acc += Ltr * (1.0f - F);
      }
    }
  }
  return acc / (float)samples;
}

// Reference path tracer, all lights, random sampling.
static V3 traceRef(const XScene& sc, V3 o, V3 d, int depth, bool insideGlass, RNG& rng, const vector<V3>& m) {
  if (depth <= 0) return V3(0, 0, 0);
  float t; int ti;
  if (!sc.hit(o, d, 1e30f, t, ti)) return V3(0, 0, 0);
  V3 p = o + d * t; const Tri& tr = sc.geo[ti]; V3 ng = tr.n; int mat = sc.mat[ti];
  if (mat == 0) {
    V3 n = dot(d, ng) < 0 ? ng : ng * -1.0f;
    V3 alb = sc.triAlbedo[ti];
    V3 L(0, 0, 0);
    int nl = (int)sc.lights.size();
    int li = rng.next() % nl;
    const Light& Lt = sc.lights[li];
    float u = rng.f(), v = rng.f();
    V3 lp = sc.sampleLight(li, u, v);
    V3 ld = lp - p; float d2 = dot(ld, ld), dist = sqrtf(d2);
    if (d2 > 1e-9f) {
      V3 ldir = ld / max(dist, 1e-6f);
      float cosP = dot(n, ldir), cosL = fabsf(dot(Lt.n, ldir));
      if (cosP > 0 && cosL > 0 && !sc.occluded(p + n * 1e-4f, ldir, dist)) {
        float g = cosP * cosL * Lt.area / d2;
        L += alb * (Lt.Le * m[li]) * (g * (float)nl / 3.14159265f);
      }
    }
    V3 dir = cosineDir(n, rng.f(), rng.f());
    L += alb * traceRef(sc, p + n * 1e-4f, dir, depth - 1, false, rng, m);
    return L;
  } else if (mat == 1) {
    V3 n = dot(d, ng) < 0 ? ng : ng * -1.0f;
    return V3(0.9f, 0.9f, 0.9f) * traceRef(sc, p + n * 1e-4f, reflectDir(d, n), depth - 1, insideGlass, rng, m);
  } else {
    V3 N = dot(d, ng) < 0 ? ng : ng * -1.0f;
    float cosi = max(0.0f, -dot(d, N));
    bool entering = !insideGlass;
    float etaI = entering ? 1.0f : 1.5f, etaT = entering ? 1.5f : 1.0f;
    float F = fresnelDielectric(cosi, etaI, etaT);
    if (rng.f() < F) {
      return traceRef(sc, p + N * 1e-4f, reflectDir(d, N), depth - 1, insideGlass, rng, m);
    }
    float eta = etaI / etaT;
    float sin2t = eta * eta * max(0.0f, 1.0f - cosi * cosi);
    if (sin2t >= 1.0f) return traceRef(sc, p + N * 1e-4f, reflectDir(d, N), depth - 1, insideGlass, rng, m);
    float cosT = sqrtf(1.0f - sin2t);
    V3 dtr; refractDir(d, N, cosi, eta, cosT, dtr);
    return traceRef(sc, p - N * 1e-4f, dtr, depth - 1, entering, rng, m);
  }
}

static void renderRefRows(const XScene& sc, V3 camPos, V3 camTgt, float fovDeg, int W, int H,
                          int spp, const vector<V3>& m, vector<float>& out, int y0, int y1, uint32_t seed) {
  V3 fwd = nrm(camTgt - camPos);
  V3 right = nrm(cross(fwd, V3(0, 0, 1)));
  V3 up = cross(right, fwd);
  float f = (H * 0.5f) / tanf(fovDeg * 0.5f * 3.14159265f / 180.0f);
  RNG rng(seed);
  for (int y = y0; y < y1; y++) for (int x = 0; x < W; x++) {
    V3 acc(0, 0, 0);
    for (int s = 0; s < spp; s++) {
      float px = x + rng.f(), py = y + rng.f();
      float cx = (px - W * 0.5f) / f, cy = -(py - H * 0.5f) / f;
      V3 dir = nrm(fwd + right * cx + up * cy);
      acc += traceRef(sc, camPos, dir, 8, false, rng, m);
    }
    acc = acc / (float)spp;
    int p = y * W + x;
    out[3 * p] = acc.x; out[3 * p + 1] = acc.y; out[3 * p + 2] = acc.z;
  }
}
static void renderRef(const XScene& sc, V3 camPos, V3 camTgt, float fovDeg, int W, int H,
                      int spp, const vector<V3>& m, vector<float>& out, uint32_t seed) {
  out.assign(3 * W * H, 0.0f);
  int nth = 2;
  vector<thread> th;
  for (int t = 0; t < nth; t++) {
    int y0 = H * t / nth, y1 = H * (t + 1) / nth;
    th.emplace_back(renderRefRows, cref(sc), camPos, camTgt, fovDeg, W, H, spp, cref(m), ref(out), y0, y1, seed + 7919u * (t + 1));
  }
  for (auto& x : th) x.join();
}

// ---------- scene ----------
struct BuildInfo { vector<Light> lights; };

static void buildGallery(XScene& sc) {
  V3 floorAlb(0.55f, 0.55f, 0.55f), ceilAlb(0.60f, 0.60f, 0.60f), backAlb(0.55f, 0.50f, 0.45f);
  V3 frontAlb(0.18f, 0.18f, 0.18f), leftAlb(0.55f, 0.20f, 0.15f), rightAlb(0.15f, 0.25f, 0.55f);
  // room interior x[-1,1] y[-1,1] z[0,1.2], inward normals
  sc.addQuad(V3(-1, -1, 0), V3(1, -1, 0), V3(1, 1, 0), V3(-1, 1, 0), 0, floorAlb);
  sc.addQuad(V3(-1, -1, 2.0f), V3(-1, 1, 2.0f), V3(1, 1, 2.0f), V3(1, -1, 2.0f), 0, ceilAlb);
  sc.addQuad(V3(-1, 1, 0), V3(1, 1, 0), V3(1, 1, 2.0f), V3(-1, 1, 2.0f), 0, backAlb);
  sc.addQuad(V3(-1, -1, 0), V3(-1, -1, 2.0f), V3(1, -1, 2.0f), V3(1, -1, 0), 0, frontAlb);
  sc.addQuad(V3(-1, -1, 0), V3(-1, 1, 0), V3(-1, 1, 2.0f), V3(-1, -1, 2.0f), 0, leftAlb);
  sc.addQuad(V3(1, -1, 0), V3(1, -1, 2.0f), V3(1, 1, 2.0f), V3(1, 1, 0), 0, rightAlb);
  // tilted planar mirror, facing the camera and the room
  {
    V3 C(-0.15f, 0.78f, 0.55f);
    V3 w(0.8660254f, -0.5f, 0.0f); // width direction
    V3 h(0.0f, 0.0f, 0.36f);       // half height
    V3 ww = w * 0.38f;
    sc.addQuad(C - ww - h, C + ww - h, C + ww + h, C - ww + h, 1);
  }
  // glass sphere
  sc.addSphere(V3(0.30f, -0.02f, 0.32f), 0.20f, 2);
  // diffuse cubes on the floor
  sc.addBox(V3(-0.45f, 0.42f, 0.16f), V3(0.16f, 0.16f, 0.16f), 0, V3(0.70f, 0.12f, 0.08f));
  sc.addBox(V3(0.38f, 0.62f, 0.12f), V3(0.12f, 0.12f, 0.12f), 0, V3(0.10f, 0.55f, 0.15f));
  // three coloured ceiling lights, invisible to the camera and not blockers
  sc.addLight(V3(-0.45f, 0.02f, 1.19f), 0.34f, 0.34f, V3(12.0f, 11.4f, 10.2f));
  sc.addLight(V3(0.36f, -0.22f, 1.19f), 0.34f, 0.34f, V3(10.0f, 2.5f, 1.5f));
  sc.addLight(V3(0.10f, 0.55f, 1.19f), 0.34f, 0.34f, V3(2.4f, 4.2f, 12.0f));
  sc.finalize();
}

// ---------- field ----------
struct XSurfel {
  float px, py, pz;
  float nx, ny, nz;
  float r;
  int mat;
  int offset; // float index into data
  int pad;
};
struct XField {
  int nLights = 0;
  int R = 16;
  vector<XSurfel> s;
  vector<float> data;
};

static XField bakeGallery(const XScene& sc, int nDiff, int nMirror, int nGlass, int R,
                          int diffSpp, int dirSamples, uint32_t seed) {
  XField f;
  f.nLights = (int)sc.lights.size();
  f.R = R;
  RNG rng(seed);

  // Area lists per material type
  auto areas = [&](int m, vector<int>& ids, double& total) {
    ids.clear(); total = 0;
    for (size_t i = 0; i < sc.geo.size(); i++) if (sc.mat[i] == m) { ids.push_back((int)i); total += sc.geo[i].area; }
  };
  auto samplePoint = [&](const vector<int>& ids, double total) {
    float a = rng.f() * (float)total;
    double acc = 0; int pick = ids.back();
    for (int id : ids) { acc += sc.geo[id].area; if (acc >= a) { pick = id; break; } }
    const Tri& t = sc.geo[pick];
    float u = rng.f(), v = rng.f();
    if (u + v > 1) { u = 1 - u; v = 1 - v; }
    return pair<int, V3>(pick, t.a + (t.b - t.a) * u + (t.c - t.a) * v);
  };

  vector<int> dIds, mIds, gIds; double dArea, mArea, gArea;
  areas(0, dIds, dArea); areas(1, mIds, mArea); areas(2, gIds, gArea);
  fprintf(stderr, "areas diffuse=%.2f mirror=%.2f glass=%.2f\n", dArea, mArea, gArea); fflush(stderr);
  f.s.reserve(nDiff + nMirror + nGlass);
  auto bakeT0 = chrono::steady_clock::now();

  // diffuse surfels: radiance basis per light
  int diffStride = 3 * f.nLights;
  for (int i = 0; i < nDiff; i++) {
    auto [ti, p] = samplePoint(dIds, dArea);
    const Tri& tr = sc.geo[ti]; V3 n = tr.n;
    XSurfel q{};
    q.px = p.x; q.py = p.y; q.pz = p.z; q.nx = n.x; q.ny = n.y; q.nz = n.z;
    q.r = sqrtf(2.0f * (float)dArea / (3.14159265f * max(1, nDiff)));
    q.mat = 0; q.offset = (int)f.data.size(); q.pad = ti;
    f.data.resize(f.data.size() + diffStride, 0.0f);
    V3 alb = sc.triAlbedo[ti];
    Shifts sh{rng.f(), rng.f(), rng.f(), rng.f(), rng.f(), rng.f()};
    for (int l = 0; l < f.nLights; l++) {
      V3 acc(0, 0, 0);
      for (int k = 0; k < diffSpp; k++) {
        // direct at the surfel for light l
        const Light& Lt = sc.lights[l];
        float u = fracf(radicalInverse(k + 1, 2) + sh.a);
        float v = fracf(radicalInverse(k + 1, 3) + sh.b);
        V3 lp = sc.sampleLight(l, u, v);
        V3 ld = lp - p; float d2 = dot(ld, ld), dist = sqrtf(d2);
        V3 Ldir(0, 0, 0);
        if (d2 > 1e-9f) {
          V3 ldir = ld / max(dist, 1e-6f);
          float cosP = dot(n, ldir), cosL = fabsf(dot(Lt.n, ldir));
          if (cosP > 0 && cosL > 0 && !sc.occluded(p + n * 1e-4f, ldir, dist)) {
            float g = cosP * cosL * Lt.area / d2;
            Ldir = alb * Lt.Le * (g / 3.14159265f);
          }
        }
        V3 dir = cosineDir(n, fracf(radicalInverse(k + 1, 5) + sh.c), fracf(radicalInverse(k + 1, 7) + sh.d));
        V3 Lind = traceOneLight(sc, p + n * 1e-4f, dir, 4, l, k, false, sh, 0);
        acc += Ldir + alb * Lind;
      }
      acc = acc / (float)diffSpp;
      f.data[q.offset + l * 3] = acc.x; f.data[q.offset + l * 3 + 1] = acc.y; f.data[q.offset + l * 3 + 2] = acc.z;
    }
    f.s.push_back(q);
    if ((i + 1) % max(1, nDiff / 4) == 0) { fprintf(stderr, "  diffuse %d/%d %.1fs\n", i + 1, nDiff, chrono::duration<double>(chrono::steady_clock::now() - bakeT0).count()); fflush(stderr); }
  }

  // Variance reduction: average each diffuse surfel's light basis with nearby
  // surfels of the same surface orientation (same normal), 4 passes.
  {
    float r = f.s[0].r;
    float cell = 2.0f * r, rad = 2.0f * r, rad2 = rad * rad;
    auto hkey = [](int x, int y, int z) -> uint64_t {
      return ((uint64_t)(x + 100000) * 200003ull + (uint64_t)(y + 100000)) * 200003ull + (uint64_t)(z + 100000);
    };
    for (int it = 0; it < 4; it++) {
      unordered_map<uint64_t, vector<int>> grid;
      for (int i = 0; i < nDiff; i++) {
        const XSurfel& q = f.s[i];
        grid[hkey((int)floorf(q.px / cell), (int)floorf(q.py / cell), (int)floorf(q.pz / cell))].push_back(i);
      }
      vector<float> nd = f.data;
      for (int i = 0; i < nDiff; i++) {
        const XSurfel& q = f.s[i];
        int cx = (int)floorf(q.px / cell), cy = (int)floorf(q.py / cell), cz = (int)floorf(q.pz / cell);
        V3 sum(0, 0, 0); int cnt = 0;
        for (int dz = -1; dz <= 1; dz++) for (int dy = -1; dy <= 1; dy++) for (int dx = -1; dx <= 1; dx++) {
          auto got = grid.find(hkey(cx + dx, cy + dy, cz + dz));
          if (got == grid.end()) continue;
          for (int j : got->second) {
            const XSurfel& o = f.s[j];
            if (q.nx * o.nx + q.ny * o.ny + q.nz * o.nz < 0.9f) continue;
            float ex = o.px - q.px, ey = o.py - q.py, ez = o.pz - q.pz;
            if (ex * ex + ey * ey + ez * ez > rad2) continue;
            for (int l = 0; l < f.nLights; l++) {
              int b = o.offset + l * 3;
              sum.x += f.data[b]; sum.y += f.data[b + 1]; sum.z += f.data[b + 2];
            }
            cnt++;
          }
        }
        if (cnt > 1) for (int l = 0; l < f.nLights; l++) {
          int b = q.offset + l * 3;
          // ws are equal-weight per light; sum over lights is averaged per slot
        }
        if (cnt > 0) {
          for (int l = 0; l < f.nLights; l++) {
            int b = q.offset + l * 3;
            V3 c(0, 0, 0); int cc2 = 0;
            for (int dz = -1; dz <= 1; dz++) for (int dy = -1; dy <= 1; dy++) for (int dx = -1; dx <= 1; dx++) {
              auto got = grid.find(hkey(cx + dx, cy + dy, cz + dz));
              if (got == grid.end()) continue;
              for (int j : got->second) {
                const XSurfel& o = f.s[j];
                if (q.nx * o.nx + q.ny * o.ny + q.nz * o.nz < 0.9f) continue;
                float ex = o.px - q.px, ey = o.py - q.py, ez = o.pz - q.pz;
                if (ex * ex + ey * ey + ez * ez > rad2) continue;
                int bb = o.offset + l * 3;
                c.x += f.data[bb]; c.y += f.data[bb + 1]; c.z += f.data[bb + 2]; cc2++;
              }
            }
            if (cc2 > 0) { nd[b] = c.x / cc2; nd[b + 1] = c.y / cc2; nd[b + 2] = c.z / cc2; }
          }
        }
      }
      f.data.swap(nd);
    }
  }

  // directional surfels for mirror and glass
  auto bakeSpec = [&](int count, const vector<int>& ids, double area, int m) {
    int stride = R * R * 3 * f.nLights;
    for (int i = 0; i < count; i++) {
      auto [ti, p] = samplePoint(ids, area);
      V3 n = sc.geo[ti].n;
      XSurfel q{};
      q.px = p.x; q.py = p.y; q.pz = p.z; q.nx = n.x; q.ny = n.y; q.nz = n.z;
      q.r = sqrtf(2.0f * (float)area / (3.14159265f * max(1, count)));
      q.mat = m; q.offset = (int)f.data.size(); q.pad = ti;
      f.data.resize(f.data.size() + stride, 0.0f);
      Shifts sh{rng.f(), rng.f(), rng.f(), rng.f(), rng.f(), rng.f()};
      for (int ty = 0; ty < R; ty++) for (int tx = 0; tx < R; tx++) {
        float u = (tx + 0.5f) / R, v = (ty + 0.5f) / R;
        V3 wo = octDecode(u, v);
        int texIdx = ty * R + tx;
        for (int l = 0; l < f.nLights; l++) {
          V3 L = leaveSpec(sc, p, n, m, wo, l, texIdx, sh, dirSamples);
          int base = q.offset + ((texIdx * f.nLights + l) * 3);
          f.data[base] = L.x; f.data[base + 1] = L.y; f.data[base + 2] = L.z;
        }
      }
      f.s.push_back(q);
      if ((i + 1) % max(1, count / 4) == 0) { fprintf(stderr, "  %s %d/%d %.1fs\n", m == 1 ? "mirror" : "glass", i + 1, count, chrono::duration<double>(chrono::steady_clock::now() - bakeT0).count()); fflush(stderr); }
    }
  };
  bakeSpec(nMirror, mIds, mArea, 1);
  bakeSpec(nGlass, gIds, gArea, 2);
  return f;
}

// ---------- view stage ----------
struct Cam { V3 pos, right, up, fwd; float f; };
static Cam makeCam(V3 pos, V3 target, float fovDeg, int H) {
  Cam c; c.pos = pos; c.fwd = nrm(target - pos);
  c.right = nrm(cross(c.fwd, V3(0, 0, 1))); c.up = cross(c.right, c.fwd);
  c.f = (H * 0.5f) / tanf(fovDeg * 0.5f * 3.14159265f / 180.0f);
  return c;
}
static inline V3 evalSurfel(const XField& f, const XSurfel& q, const vector<V3>& mul, V3 camPos) {
  V3 L(0, 0, 0);
  if (q.mat == 0) {
    for (int l = 0; l < f.nLights; l++) {
      int b = q.offset + l * 3;
      L.x += mul[l].x * f.data[b]; L.y += mul[l].y * f.data[b + 1]; L.z += mul[l].z * f.data[b + 2];
    }
  } else {
    V3 n(q.nx, q.ny, q.nz);
    V3 wo = nrm(camPos - V3(q.px, q.py, q.pz));
    float u, v; octEncode(wo, u, v);
    float fx = u * f.R - 0.5f, fy = v * f.R - 0.5f;
    int x0 = (int)floorf(fx), y0 = (int)floorf(fy);
    float tx = fx - x0, ty = fy - y0;
    for (int l = 0; l < f.nLights; l++) {
      V3 csum(0, 0, 0);
      for (int dy = 0; dy <= 1; dy++) for (int dx = 0; dx <= 1; dx++) {
        int xx = max(0, min(f.R - 1, x0 + dx)), yy = max(0, min(f.R - 1, y0 + dy));
        float w = (dx ? tx : 1 - tx) * (dy ? ty : 1 - ty);
        int b = q.offset + (((yy * f.R + xx) * f.nLights + l) * 3);
        csum.x += w * f.data[b]; csum.y += w * f.data[b + 1]; csum.z += w * f.data[b + 2];
      }
      L.x += mul[l].x * csum.x; L.y += mul[l].y * csum.y; L.z += mul[l].z * csum.z;
    }
  }
  return L;
}

static void radixSort(vector<uint32_t>& keys, vector<uint32_t>& idx, vector<uint32_t>& tk, vector<uint32_t>& ti) {
  size_t n = keys.size();
  for (int shift = 0; shift < 32; shift += 8) {
    size_t cnt[256] = {0};
    for (size_t i = 0; i < n; i++) cnt[(keys[i] >> shift) & 255]++;
    size_t pos[256], sum = 0;
    for (int b = 0; b < 256; b++) { pos[b] = sum; sum += cnt[b]; }
    for (size_t i = 0; i < n; i++) {
      uint32_t b = (keys[i] >> shift) & 255;
      tk[pos[b]] = keys[i]; ti[pos[b]] = idx[i]; pos[b]++;
    }
    keys.swap(tk); idx.swap(ti);
  }
}

// Uniform grid over diffuse surfels: nearest baked radiance at a ray hit point.
struct DiffGrid {
  float cell = 0.04f;
  V3 mn{-1.05f, -1.05f, -0.05f}, mx{1.05f, 1.05f, 2.05f};
  int nx = 0, ny = 0, nz = 0;
  vector<int> head, next;
  void build(const XField& f) {
    nx = (int)ceilf((mx.x - mn.x) / cell); ny = (int)ceilf((mx.y - mn.y) / cell); nz = (int)ceilf((mx.z - mn.z) / cell);
    head.assign(nx * ny * nz, -1); next.assign(f.s.size(), -1);
    for (int i = 0; i < (int)f.s.size(); i++) {
      const XSurfel& q = f.s[i];
      if (q.mat != 0) continue;
      int ix = max(0, min(nx - 1, (int)((q.px - mn.x) / cell)));
      int iy = max(0, min(ny - 1, (int)((q.py - mn.y) / cell)));
      int iz = max(0, min(nz - 1, (int)((q.pz - mn.z) / cell)));
      int c = (iz * ny + iy) * nx + ix;
      next[i] = head[c]; head[c] = i;
    }
  }
  V3 evalDiffuse(const XField& f, int ti, V3 p, const vector<V3>& mul) const {
    int cx = max(0, min(nx - 1, (int)((p.x - mn.x) / cell)));
    int cy = max(0, min(ny - 1, (int)((p.y - mn.y) / cell)));
    int cz = max(0, min(nz - 1, (int)((p.z - mn.z) / cell)));
    V3 sum(0, 0, 0); float sw = 0.0f;
    const float inv2s2 = 1.0f / (2.0f * 0.05f * 0.05f);
    for (int dz = -1; dz <= 1; dz++) for (int dy = -1; dy <= 1; dy++) for (int dx = -1; dx <= 1; dx++) {
      int x = cx + dx, y = cy + dy, z = cz + dz;
      if (x < 0 || x >= nx || y < 0 || y >= ny || z < 0 || z >= nz) continue;
      for (int i = head[(z * ny + y) * nx + x]; i >= 0; i = next[i]) {
        const XSurfel& q = f.s[i];
        if (q.pad != ti) continue;
        float ex = q.px - p.x, ey = q.py - p.y, ez = q.pz - p.z;
        float w = expf(-(ex * ex + ey * ey + ez * ez) * inv2s2);
        for (int l = 0; l < f.nLights; l++) {
          int b = q.offset + l * 3;
          sum.x += w * mul[l].x * f.data[b]; sum.y += w * mul[l].y * f.data[b + 1]; sum.z += w * mul[l].z * f.data[b + 2];
        }
        sw += w;
      }
    }
    if (sw > 1e-6f) return sum / sw;
    int si = nearest(f, ti, p);
    if (si < 0) return V3(0, 0, 0);
    return evalSurfel(f, f.s[si], mul, V3(0, 0, 0));
  }
  int nearest(const XField& f, int ti, V3 p) const {
    int cx = max(0, min(nx - 1, (int)((p.x - mn.x) / cell)));
    int cy = max(0, min(ny - 1, (int)((p.y - mn.y) / cell)));
    int cz = max(0, min(nz - 1, (int)((p.z - mn.z) / cell)));
    int best = -1; float bd = 1e30f;
    for (int r = 0; r <= 3; r++) {
      for (int dz = -r; dz <= r; dz++) for (int dy = -r; dy <= r; dy++) for (int dx = -r; dx <= r; dx++) {
        if (max(abs(dx), max(abs(dy), abs(dz))) != r) continue;
        int x = cx + dx, y = cy + dy, z = cz + dz;
        if (x < 0 || x >= nx || y < 0 || y >= ny || z < 0 || z >= nz) continue;
        for (int i = head[(z * ny + y) * nx + x]; i >= 0; i = next[i]) {
          const XSurfel& q = f.s[i];
          if (q.pad != ti) continue;
          float ex = q.px - p.x, ey = q.py - p.y, ez = q.pz - p.z;
          float d2 = ex * ex + ey * ey + ez * ez;
          if (d2 < bd) { bd = d2; best = i; }
        }
      }
      if (best >= 0) break;
    }
    return best;
  }
};

// Exact specular rays against the baked diffuse field. A diffuse hit reads the
// baked radiance basis for the current light state; mirror and glass paths
// reflect and refract through the real geometry, with Fresnel and TIR.
static V3 evalHybrid(const XScene& sc, const XField& f, const DiffGrid& g, const vector<V3>& mul,
                     V3 o, V3 d, int depth, bool insideGlass) {
  if (depth <= 0) return V3(0, 0, 0);
  float t; int ti;
  if (!sc.hit(o, d, 1e30f, t, ti)) return V3(0, 0, 0);
  V3 p = o + d * t;
  const Tri& tr = sc.geo[ti];
  int m = sc.mat[ti];
  if (m == 0) {
    return g.evalDiffuse(f, ti, p, mul);
  }
  V3 ng = tr.n;
  V3 N = dot(d, ng) < 0 ? ng : ng * -1.0f;
  if (m == 1) {
    return V3(0.9f, 0.9f, 0.9f) * evalHybrid(sc, f, g, mul, p + N * 1e-4f, reflectDir(d, N), depth - 1, insideGlass);
  }
  bool entering = !insideGlass;
  float etaI = entering ? 1.0f : 1.5f, etaT = entering ? 1.5f : 1.0f;
  float cosi = max(0.0f, -dot(d, N));
  float F = fresnelDielectric(cosi, etaI, etaT);
  V3 refl = evalHybrid(sc, f, g, mul, p + N * 1e-4f, reflectDir(d, N), depth - 1, insideGlass);
  float eta = etaI / etaT;
  float sin2t = eta * eta * max(0.0f, 1.0f - cosi * cosi);
  if (sin2t >= 1.0f) return refl;
  float cosT = sqrtf(1.0f - sin2t);
  V3 dtr; refractDir(d, N, cosi, eta, cosT, dtr);
  V3 trans = evalHybrid(sc, f, g, mul, p - N * 1e-4f, dtr, depth - 1, entering);
  return refl * F + trans * (1.0f - F);
}

static const int TILE = 16;
struct Timings { double keys = 0, sort = 0, blend = 0, total = 0; };

static void renderExt(const XField& f, const XScene& sc, const Cam& cam, int W, int H, const vector<V3>& mul,
                      vector<float>& out, Timings& tm, int SS = 2) {
  int IW = W * SS, IH = H * SS;
  Cam hc = cam; hc.f *= (float)SS;
  int S = (int)f.s.size();
  int TX = (IW + TILE - 1) / TILE, TY = (IH + TILE - 1) / TILE;
  vector<uint32_t> keys(S), idx(S), tk(S), ti(S);
  vector<float> sx(S), sy(S), pr(S), depth(S);
  // Screen-space triangle of each face. A splat is clipped to the face it
  // belongs to, so its soft footprint cannot spill past a mesh edge.
  struct TriClip { float a[3], b[3], c[3], len[3]; float sign; bool ok; bool use[3]; float bx0, bx1, by0, by1; };
  vector<TriClip> clips(sc.geo.size());
  // Which triangle edges are real outlines or sharp creases? Only those clip
  // a splat. Edges shared by two smooth visible faces stay open so their
  // splats blend without seams.
  auto vkey = [](V3 p) {
    char buf[64];
    snprintf(buf, sizeof(buf), "%d,%d,%d", (int)lroundf(p.x * 20000.0f), (int)lroundf(p.y * 20000.0f), (int)lroundf(p.z * 20000.0f));
    return string(buf);
  };
  auto ekey = [&](V3 p, V3 q) {
    string a = vkey(p), b = vkey(q);
    return a < b ? a + "|" + b : b + "|" + a;
  };
  unordered_map<string, vector<int>> edgeTris;
  int en[3][2] = {{0, 1}, {1, 2}, {2, 0}};
  for (size_t t = 0; t < sc.geo.size(); t++) {
    V3 vs[3] = {sc.geo[t].a, sc.geo[t].b, sc.geo[t].c};
    for (int k = 0; k < 3; k++) edgeTris[ekey(vs[en[k][0]], vs[en[k][1]])].push_back((int)t);
  }
  vector<unsigned char> frontFace(sc.geo.size(), 0);
  for (size_t t = 0; t < sc.geo.size(); t++) {
    const Tri& tr = sc.geo[t];
    frontFace[t] = dot(tr.n, hc.pos - (tr.a + tr.b + tr.c) * (1.0f / 3.0f)) > 0 ? 1 : 0;
  }
  for (size_t t = 0; t < sc.geo.size(); t++) {
    TriClip& tc = clips[t];
    tc.ok = false; tc.use[0] = tc.use[1] = tc.use[2] = false;
    const Tri& tr = sc.geo[t];
    V3 vs[3] = {tr.a, tr.b, tr.c};
    float px[3], py[3];
    bool front = true;
    for (int j = 0; j < 3; j++) {
      V3 d = vs[j] - hc.pos;
      float zz = dot(d, hc.fwd);
      if (zz < 0.05f) { front = false; break; }
      px[j] = IW * 0.5f + hc.f * dot(d, hc.right) / zz;
      py[j] = IH * 0.5f - hc.f * dot(d, hc.up) / zz;
    }
    if (!front) continue;
    float area2 = (px[1] - px[0]) * (py[2] - py[0]) - (py[1] - py[0]) * (px[2] - px[0]);
    if (fabsf(area2) < 1e-4f) continue;
    tc.sign = area2 > 0 ? 1.0f : -1.0f;
    tc.bx0 = min(px[0], min(px[1], px[2])); tc.bx1 = max(px[0], max(px[1], px[2]));
    tc.by0 = min(py[0], min(py[1], py[2])); tc.by1 = max(py[0], max(py[1], py[2]));
    for (int k = 0; k < 3; k++) {
      int i0 = en[k][0], i1 = en[k][1];
      float dx = px[i1] - px[i0], dy = py[i1] - py[i0];
      tc.a[k] = -dy; tc.b[k] = dx;
      tc.c[k] = dy * px[i0] - dx * py[i0];
      tc.len[k] = max(1e-4f, sqrtf(dx * dx + dy * dy));
      const vector<int>& adj = edgeTris[ekey(vs[i0], vs[i1])];
      bool outline = false;
      for (int other : adj) {
        if (other == (int)t) continue;
        if (!frontFace[other] || dot(tr.n, sc.geo[other].n) < 0.85f) { outline = true; break; }
      }
      if (adj.size() <= 1) outline = true;
      tc.use[k] = outline;
    }
    tc.ok = true;
  }
  auto t0 = chrono::steady_clock::now();
  float zmin = 1e30f, zmax = -1e30f;
  for (int i = 0; i < S; i++) {
    const XSurfel& q = f.s[i];
    V3 n(q.nx, q.ny, q.nz);
    // backface cull
    if (dot(n, hc.pos - V3(q.px, q.py, q.pz)) <= 0) { keys[i] = 0xFFFFFFFDu; idx[i] = i; depth[i] = 0; continue; }
    V3 d(q.px - hc.pos.x, q.py - hc.pos.y, q.pz - hc.pos.z);
    float x = dot(d, hc.right), y = dot(d, hc.up), zz = dot(d, hc.fwd);
    if (zz < 0.05f) { keys[i] = 0xFFFFFFFFu; idx[i] = i; depth[i] = 0; continue; }
    float px = IW * 0.5f + hc.f * x / zz, py = IH * 0.5f - hc.f * y / zz;
    float r = q.r * hc.f / zz, z = len(d);
    sx[i] = px; sy[i] = py; pr[i] = r; depth[i] = z;
    zmin = min(zmin, z); zmax = max(zmax, z);
  }
  float zr = max(1e-6f, zmax - zmin);
  for (int i = 0; i < S; i++) {
    if (keys[i] >= 0xFFFFFFFDu) continue;
    float m = pr[i] + 3.0f;
    if (sx[i] + m < 0 || sx[i] - m >= IW || sy[i] + m < 0 || sy[i] - m >= IH) { keys[i] = 0xFFFFFFFEu; idx[i] = i; continue; }
    int txp = max(0, min(TX - 1, (int)sx[i] / TILE)), typ = max(0, min(TY - 1, (int)sy[i] / TILE));
    uint32_t tile = (uint32_t)(typ * TX + txp) & 0xFFFFu;
    uint32_t dq = (uint32_t)max(0, min(65535, (int)((depth[i] - zmin) / zr * 65535.0f)));
    keys[i] = (dq << 16) | tile; idx[i] = i;
  }
  tm.keys = chrono::duration<double>(chrono::steady_clock::now() - t0).count();
  auto t1 = chrono::steady_clock::now();
  radixSort(keys, idx, tk, ti);
  tm.sort = chrono::duration<double>(chrono::steady_clock::now() - t1).count();
  auto t2 = chrono::steady_clock::now();
  int dbgx = -1, dbgy = -1;
  if (const char* e = getenv("VTF_DEBUG_PIX")) sscanf(e, "%d,%d", &dbgx, &dbgy);
  int P = IW * IH;
  // Mask of pixels that can see a mirror or glass surface; only these need
  // the exact specular ray pass.
  vector<unsigned char> specMask(P, 0);
  for (size_t t = 0; t < sc.geo.size(); t++) {
    if (sc.mat[t] == 0 || !frontFace[t] || !clips[t].ok) continue;
    const TriClip& tc = clips[t];
    int xa = max(0, (int)floorf(tc.bx0)), xb = min(IW - 1, (int)ceilf(tc.bx1));
    int ya = max(0, (int)floorf(tc.by0)), yb = min(IH - 1, (int)ceilf(tc.by1));
    for (int y = ya; y <= yb; y++) for (int x = xa; x <= xb; x++) {
      float fx = x + 0.5f, fy = y + 0.5f;
      bool inside = true;
      for (int k = 0; k < 3; k++) {
        float dist = tc.sign * (tc.a[k] * fx + tc.b[k] * fy + tc.c[k]);
        if (dist < -0.75f * tc.len[k]) { inside = false; break; }
      }
      if (inside) specMask[y * IW + x] = 1;
    }
  }
  vector<float> rgb(3 * P, 0.0f), wsum(P, 0.0f);
  // Primary visibility per subpixel: which surface does the camera really see?
  // A splat is accepted only if it lies on that surface.
  vector<float> hT(P, 1e30f), hNx(P, 0), hNy(P, 0), hNz(P, 0);
  vector<int> hMat(P, -1);
  for (int y = 0; y < IH; y++) for (int x = 0; x < IW; x++) {
    float sx = ((x + 0.5f) - IW * 0.5f) / hc.f;
    float sy = -((y + 0.5f) - IH * 0.5f) / hc.f;
    V3 dir = nrm(hc.fwd + hc.right * sx + hc.up * sy);
    float t; int ti;
    if (sc.hit(hc.pos, dir, 1e30f, t, ti)) {
      int p = y * IW + x;
      hT[p] = t; hMat[p] = sc.mat[ti];
      hNx[p] = sc.geo[ti].n.x; hNy[p] = sc.geo[ti].n.y; hNz[p] = sc.geo[ti].n.z;
    }
  }
  for (int k = 0; k < S; k++) {
    if (keys[k] >= 0xFFFFFFFEu) continue;
    int i = (int)idx[k];
    const XSurfel& q = f.s[i];
    float sig = max(pr[i] * 0.50f, 0.5f);
    float reach = 4.0f * sig, inv2s2 = 1.0f / (2.0f * sig * sig);
    float cutoff = (q.r < 0.002f) ? 0.02f : 0.0005f;
    int x0 = max(0, (int)floorf(sx[i] - reach)), x1 = min(IW - 1, (int)ceilf(sx[i] + reach));
    int y0 = max(0, (int)floorf(sy[i] - reach)), y1 = min(IH - 1, (int)ceilf(sy[i] + reach));
    V3 L = evalSurfel(f, q, mul, hc.pos);
    float z = depth[i];
    const TriClip& tc = clips[q.pad];
    for (int y = y0; y <= y1; y++) {
      float dy = (y + 0.5f) - sy[i];
      for (int x = x0; x <= x1; x++) {
        float dx = (x + 0.5f) - sx[i];
        float w = expf(-(dx * dx + dy * dy) * inv2s2);
        if (w < cutoff) continue;
        if (tc.ok) {
          float fx = x + 0.5f, fy = y + 0.5f;
          const float tol = 0.75f;
          bool inside = true;
          for (int k = 0; k < 3; k++) {
            if (!tc.use[k]) continue;
            float dist = tc.sign * (tc.a[k] * fx + tc.b[k] * fy + tc.c[k]);
            if (dist < -tol * tc.len[k]) { inside = false; break; }
          }
          if (!inside) continue;
        }
        int p = y * IW + x;
        if (hMat[p] < 0) continue;
        if (hMat[p] != 0) continue; // specular pixel is resolved by exact rays below
        float nd = hNx[p] * q.nx + hNy[p] * q.ny + hNz[p] * q.nz;
        if (nd < 0.85f) continue;
        float ztol = 1.5f * q.r + 0.012f * z + 0.001f;
        if (fabsf(z - hT[p]) > ztol) continue;
        rgb[3 * p] += w * L.x; rgb[3 * p + 1] += w * L.y; rgb[3 * p + 2] += w * L.z;
        wsum[p] += w;
      }
    }
  }
  for (int p = 0; p < P; p++) {
    if (wsum[p] > 1e-8f) { rgb[3 * p] /= wsum[p]; rgb[3 * p + 1] /= wsum[p]; rgb[3 * p + 2] /= wsum[p]; }
    else rgb[3 * p] = rgb[3 * p + 1] = rgb[3 * p + 2] = 0.0f;
  }
  if (dbgx >= 0) {
    for (int j = 0; j < SS; j++) for (int i2 = 0; i2 < SS; i2++) {
      int xx = dbgx * SS + i2, yy = dbgy * SS + j, p = yy * IW + xx;
      float sx = ((xx + 0.5f) - IW * 0.5f) / hc.f, sy = -((yy + 0.5f) - IH * 0.5f) / hc.f;
      V3 dir = nrm(hc.fwd + hc.right * sx + hc.up * sy);
      float t; int ti = -1; bool hit = sc.hit(hc.pos, dir, 1e30f, t, ti);
      V3 hp = hc.pos + dir * t;
      printf("# sub(%d,%d) wsum=%.6f rgb=(%.4f %.4f %.4f) hit=%d ti=%d mat=%d z=%.4f p=(%.3f %.3f %.3f) n=(%.2f %.2f %.2f)\n", xx, yy, wsum[p], rgb[3*p], rgb[3*p+1], rgb[3*p+2], hit, ti, hit ? sc.mat[ti] : -1, hit ? t : 0.0f, hp.x, hp.y, hp.z, hit ? sc.geo[ti].n.x : 0.0f, hit ? sc.geo[ti].n.y : 0.0f, hit ? sc.geo[ti].n.z : 0.0f);
    }
  }
  // Specular pixels: exact rays against the baked diffuse field.
  DiffGrid grid; grid.build(f);
  for (int y = 0; y < IH; y++) for (int x = 0; x < IW; x++) {
    if (!specMask[y * IW + x]) continue;
    float sx = ((x + 0.5f) - IW * 0.5f) / hc.f;
    float sy = -((y + 0.5f) - IH * 0.5f) / hc.f;
    V3 dir = nrm(hc.fwd + hc.right * sx + hc.up * sy);
    float t; int ti;
    if (sc.hit(hc.pos, dir, 1e30f, t, ti) && sc.mat[ti] != 0) {
      V3 L = evalHybrid(sc, f, grid, mul, hc.pos, dir, 8, false);
      int p = y * IW + x;
      rgb[3 * p] = L.x; rgb[3 * p + 1] = L.y; rgb[3 * p + 2] = L.z;
    }
  }
  out.assign(3 * W * H, 0.0f);
  if (SS == 1) { out.swap(rgb); }
  else {
    float inv = 1.0f / (float)(SS * SS);
    for (int y = 0; y < H; y++) for (int x = 0; x < W; x++) {
      float r = 0, g = 0, b = 0;
      for (int j = 0; j < SS; j++) for (int i2 = 0; i2 < SS; i2++) {
        int pi = (y * SS + j) * IW + (x * SS + i2);
        r += rgb[3 * pi]; g += rgb[3 * pi + 1]; b += rgb[3 * pi + 2];
      }
      int p = y * W + x;
      out[3 * p] = r * inv; out[3 * p + 1] = g * inv; out[3 * p + 2] = b * inv;
    }
  }
  tm.blend = chrono::duration<double>(chrono::steady_clock::now() - t2).count();
  tm.total = chrono::duration<double>(chrono::steady_clock::now() - t0).count();
}

static void saveField(const string& path, const XField& f) {
  ofstream o(path, ios::binary);
  int hdr[4] = {1234567, f.nLights, f.R, (int)f.s.size()};
  int dn = (int)f.data.size();
  o.write((char*)hdr, sizeof(hdr)); o.write((char*)&dn, sizeof(int));
  o.write((char*)f.s.data(), f.s.size() * sizeof(XSurfel));
  o.write((char*)f.data.data(), f.data.size() * sizeof(float));
}
static XField loadField(const string& path) {
  ifstream in(path, ios::binary);
  XField f; int hdr[4], dn = 0;
  in.read((char*)hdr, sizeof(hdr)); in.read((char*)&dn, sizeof(int));
  f.nLights = hdr[1]; f.R = hdr[2]; f.s.resize(hdr[3]); f.data.resize(dn);
  in.read((char*)f.s.data(), f.s.size() * sizeof(XSurfel));
  in.read((char*)f.data.data(), f.data.size() * sizeof(float));
  return f;
}
static void savePPM(const string& path, const vector<float>& img, int W, int H) {
  ofstream f(path, ios::binary);
  f << "P6\n" << W << " " << H << "\n255\n";
  for (int i = 0; i < W * H; i++) for (int c = 0; c < 3; c++) {
    float v = max(0.0f, min(1.0f, img[3 * i + c]));
    v = v <= 0.0031308f ? v * 12.92f : 1.055f * powf(v, 1.0f / 2.4f) - 0.055f;
    f.put((char)(int)(v * 255.0f + 0.5f));
  }
}
static inline double srgb01(float x) {
  double v = max(0.0, min(1.0, (double)x));
  return v <= 0.0031308 ? v * 12.92 : 1.055 * pow(v, 1.0 / 2.4) - 0.055;
}
static double pixelRMSE(const vector<float>& a, const vector<float>& b) {
  double s = 0; size_t n = a.size();
  for (size_t i = 0; i < n; i++) { double d = srgb01(a[i]) - srgb01(b[i]); s += d * d; }
  return sqrt(s / (double)n);
}

int main(int argc, char** argv) {
  string mode = argc > 1 ? argv[1] : "solve";
  string outDir = "extrun";
  system("mkdir -p extrun");
  int nDiff = 320000, nMirror = 0, nGlass = 0, R = 20;
  int diffSpp = 32, dirSamples = 0;
  uint32_t seed = 4242;

  if (mode == "probe") {
    XScene sc; buildGallery(sc);
    V3 camPos(0.15f, -0.92f, 0.52f), cs(0.30f, -0.02f, 0.32f); float R = 0.20f;
    for (float ang : {0.0f, 4.0f, 8.0f, 11.0f, 12.4f}) {
      V3 toC = nrm(cs - camPos);
      V3 right = nrm(cross(toC, V3(0,0,1)));
      V3 d = nrm(toC + right * tanf(ang * 3.14159265f / 180.0f));
      float t; int ti;
      if (!sc.hit(camPos, d, 1e30f, t, ti)) continue;
      V3 p = camPos + d * t; V3 n = sc.geo[ti].n; V3 wo = d * -1.0f;
      if (sc.mat[ti] != 2) { printf("ang %.0f miss glass mat=%d\n", ang, sc.mat[ti]); continue; }
      for (int l = 0; l < 3; l++) {
        vector<V3> mul(3, V3(0,0,0)); mul[l] = V3(1,1,1);
        Shifts sh{0.13f,0.27f,0.41f,0.55f,0.69f,0.83f};
        V3 lv = leaveSpec(sc, p, n, 2, wo, l, 0, sh, 64);
        RNG rng(123 + l * 31 + (int)ang);
        V3 ref(0,0,0);
        for (int s2 = 0; s2 < 2000; s2++) ref += traceRef(sc, camPos, d, 8, false, rng, mul);
        ref = ref / 2000.0f;
        printf("ang %.0f l %d  leave (%.3f %.3f %.3f)  ref (%.3f %.3f %.3f)\n", ang, l, lv.x, lv.y, lv.z, ref.x, ref.y, ref.z);
      }
    }
    return 0;
  }
  if (mode == "ref") {
    XScene sc; buildGallery(sc);
    int W = 480, H = 270;
    V3 camPos(0.15f, -0.92f, 0.52f), camTgt(0.02f, 0.35f, 0.42f);
    vector<V3> mul = {V3(1,1,1), V3(1,1,1), V3(1,1,1)};
    vector<float> img;
    auto t0 = chrono::steady_clock::now();
    renderRef(sc, camPos, camTgt, 42.0f, W, H, 96, mul, img, 777);
    savePPM("extrun/ref_all.ppm", img, W, H);
    printf("# ref 480x270 96spp time=%.2f\n", chrono::duration<double>(chrono::steady_clock::now() - t0).count());
    return 0;
  }
  if (mode == "view") {
    XScene sc; buildGallery(sc);
    XField f = loadField("extrun/field.bin");
    int W = 480, H = 270;
    V3 camPos(0.15f, -0.92f, 0.52f), camTgt(0.02f, 0.35f, 0.42f);
    vector<V3> mul = {V3(1,1,1), V3(1,1,1), V3(1,1,1)};
    Cam cam = makeCam(camPos, camTgt, 42.0f, H);
    vector<float> img; Timings tm;
    renderExt(f, sc, cam, W, H, mul, img, tm, 2);
    savePPM("extrun/view_all.ppm", img, W, H);
    printf("# view %dx%d total=%.3f keys=%.4f sort=%.4f blend=%.4f\n", W, H, tm.total, tm.keys, tm.sort, tm.blend);
    return 0;
  }
  if (mode == "solve") {
    XScene sc; buildGallery(sc);
    printf("# gallery scene: %zu tris, %zu lights\n", sc.geo.size(), sc.lights.size()); fflush(stdout);
    auto t0 = chrono::steady_clock::now();
    XField f = bakeGallery(sc, nDiff, nMirror, nGlass, R, diffSpp, dirSamples, seed);
    auto t1 = chrono::steady_clock::now();
    double bakeTime = chrono::duration<double>(t1 - t0).count();
    saveField("extrun/field.bin", f);
    size_t bytes = f.data.size() * sizeof(float) + f.s.size() * sizeof(XSurfel);
    printf("# baked S=%zu (diff %d, mirror %d, glass %d) R=%d lights=%d bakeTime=%.2f fieldMB=%.1f\n",
           f.s.size(), nDiff, nMirror, nGlass, R, f.nLights, bakeTime, bytes / 1048576.0); fflush(stdout);

    int W = 160, H = 90;
    V3 camPos(0.15f, -0.92f, 0.52f), camTgt(0.02f, 0.35f, 0.42f);
    float fov = 42.0f;
    Cam cam = makeCam(camPos, camTgt, fov, H);

    struct State { string name; vector<V3> mul; };
    vector<State> states = {
      {"all",  {V3(1,1,1), V3(1,1,1), V3(1,1,1)}},
      {"warm", {V3(1,1,1), V3(0.08f,0.08f,0.08f), V3(0.08f,0.08f,0.08f)}},
      {"red",  {V3(0.08f,0.08f,0.08f), V3(1,1,1), V3(0.08f,0.08f,0.08f)}},
      {"blue", {V3(0.08f,0.08f,0.08f), V3(0.08f,0.08f,0.08f), V3(1,1,1)}},
    };
    int ptSpp = 256;
    for (auto& st : states) {
      vector<float> vimg; Timings tm;
      renderExt(f, sc, cam, W, H, st.mul, vimg, tm, 2);
      vector<float> pimg;
      auto pa = chrono::steady_clock::now();
      renderRef(sc, camPos, camTgt, fov, W, H, ptSpp, st.mul, pimg, 1234);
      double ptTime = chrono::duration<double>(chrono::steady_clock::now() - pa).count();
      char nm[128], path[256];
      snprintf(path, sizeof(path), "%s/vtf_%s.ppm", outDir.c_str(), st.name.c_str()); savePPM(path, vimg, W, H);
      snprintf(path, sizeof(path), "%s/pt_%s.ppm", outDir.c_str(), st.name.c_str()); savePPM(path, pimg, W, H);
      double r = pixelRMSE(vimg, pimg);
      printf("# state %s view=%.4f keys=%.4f sort=%.4f blend=%.4f ptTime=%.2f rmse_vs_pt=%.5f psnr=%.2f dB\n",
             st.name.c_str(), tm.total, tm.keys, tm.sort, tm.blend, ptTime, r, r > 0 ? 20.0 * log10(1.0 / r) : 99.0);
      fflush(stdout);
    }
    // write a couple of larger stills from the same field
    int LW = 480, LH = 270;
    Cam lcam = makeCam(camPos, camTgt, fov, LH);
    for (int si = 0; si < 4; si++) {
      auto& st = states[si];
      vector<float> img; Timings tm;
      renderExt(f, sc, lcam, LW, LH, st.mul, img, tm, 2);
      char path[256]; snprintf(path, sizeof(path), "%s/hero_%s.ppm", outDir.c_str(), st.name.c_str());
      savePPM(path, img, LW, LH);
      printf("# hero %s %dx%d view=%.4f\n", st.name.c_str(), LW, LH, tm.total);
    }
    return 0;
  }
  fprintf(stderr, "usage: vtf_ext solve\n");
  return 1;
}
