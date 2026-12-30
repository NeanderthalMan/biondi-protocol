/* 3-D elastic waves in rock with air-filled voids. Staggered grid, second order (Virieux 1986); air is cells of zero stiffness,
   so the ground surface and the void walls are both stress-free with no special boundary code. Called by biondi/waves.py.

   waves IN OUT nx ny nz air dx dt steps every kind sx sy sz sponge
   IN: nx*ny*nz bytes, 1 = air, z down and fastest; then vp, vs, rho as doubles; then `steps` floats of force.
   kind 0: vertical point force (N) on the surface at sx, sy. kind 1 / 2: sheet of force (N per m2) at depth index sz, vertical / along x,
   which sends a plane P / S wave upwards. A plane wave would be
   eaten by absorbing sides, so there the sides absorb only the difference from the same wave in rock with no room, run alongside on 2 x 2 columns.
   OUT, every `every` steps: surface vz and vx maps (nx*ny floats each), then the vz slice through y = ny/2 (nx*nz). */
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

typedef struct {
    int nx, ny, nz, air;
    float *vx, *vy, *vz, *xx, *yy, *zz, *xy, *xz, *yz, *bx, *by, *bz, *l, *g, *gxy, *gxz, *gyz;
} Block;

static float *field(const Block *b) { float *p = calloc((size_t)b->nx * b->ny * b->nz, 4); if (!p) exit(3); return p; }
#define AT(i, j) ((((size_t)(i) + b->nx) % b->nx * b->ny + ((j) + b->ny) % b->ny) * b->nz)
#define S(i, j, k) (!a[AT(i, j) + ((k) < b->nz ? (k) : b->nz - 1)])

static void fill(Block *b, const unsigned char *a, float lam, float mu, float rho, float h) {
    float **all[] = {&b->vx, &b->vy, &b->vz, &b->xx, &b->yy, &b->zz, &b->xy, &b->xz, &b->yz, &b->bx, &b->by, &b->bz, &b->l, &b->g, &b->gxy, &b->gxz, &b->gyz};
    for (int i = 0; i < 17; i++) *all[i] = field(b);
    for (int i = 0; i < b->nx; i++) for (int j = 0; j < b->ny; j++) for (int k = 0; k < b->nz; k++) {
        size_t q = AT(i, j) + k;
        int o = S(i, j, k), x = S(i + 1, j, k), y = S(i, j + 1, k), z = S(i, j, k + 1);
        /* density is the mean of the two cells a velocity sits between; zero stiffness anywhere around a shear stress makes it zero */
        b->bx[q] = o + x ? 2 / (rho * (o + x)) * h : 0;
        b->by[q] = o + y ? 2 / (rho * (o + y)) * h : 0;
        b->bz[q] = o + z ? 2 / (rho * (o + z)) * h : 0;
        b->l[q] = o * lam * h; b->g[q] = o * 2 * mu * h;
        b->gxy[q] = o && x && y && S(i + 1, j + 1, k) ? mu * h : 0;
        b->gxz[q] = o && x && z && S(i + 1, j, k + 1) ? mu * h : 0;
        b->gyz[q] = o && y && z && S(i, j + 1, k + 1) ? mu * h : 0;
    }
}

/* wx, wy, wz: absorbing weights, 1 inside. r: the block whose motion the sides pull towards. */
static void velocities(Block *b, const Block *r, const float *wx, const float *wy, const float *wz) {
    float *restrict vx = b->vx, *restrict vy = b->vy, *restrict vz = b->vz;
    const float *xx = b->xx, *yy = b->yy, *zz = b->zz, *xy = b->xy, *xz = b->xz, *yz = b->yz, *bx = b->bx, *by = b->by, *bz = b->bz;
    for (int i = 0; i < b->nx; i++) for (int j = 0; j < b->ny; j++) {
        size_t q = AT(i, j), xp = AT(i + 1, j), xm = AT(i - 1, j), yp = AT(i, j + 1), ym = AT(i, j - 1);
        float w = wx[i] * wy[j], u = 1 - w;
        #pragma clang loop vectorize(assume_safety)
        for (int k = 1; k < b->nz - 1; k++) {
            float d = w * wz[k];
            vx[q + k] = u * r->vx[k] + d * (vx[q + k] + bx[q + k] * (xx[xp + k] - xx[q + k] + xy[q + k] - xy[ym + k] + xz[q + k] - xz[q + k - 1]));
            vy[q + k] = u * r->vy[k] + d * (vy[q + k] + by[q + k] * (yy[yp + k] - yy[q + k] + xy[q + k] - xy[xm + k] + yz[q + k] - yz[q + k - 1]));
            vz[q + k] = u * r->vz[k] + d * (vz[q + k] + bz[q + k] * (zz[q + k + 1] - zz[q + k] + xz[q + k] - xz[xm + k] + yz[q + k] - yz[ym + k]));
        }
    }
}

static void stresses(Block *b, const Block *r, const float *wx, const float *wy, const float *wz) {
    const float *vx = b->vx, *vy = b->vy, *vz = b->vz, *l = b->l, *g = b->g, *gxy = b->gxy, *gxz = b->gxz, *gyz = b->gyz;
    float *xx = b->xx, *yy = b->yy, *zz = b->zz, *xy = b->xy, *xz = b->xz, *yz = b->yz;
    for (int i = 0; i < b->nx; i++) for (int j = 0; j < b->ny; j++) {
        size_t q = AT(i, j), xp = AT(i + 1, j), xm = AT(i - 1, j), yp = AT(i, j + 1), ym = AT(i, j - 1);
        float w = wx[i] * wy[j], u = 1 - w;
        #pragma clang loop vectorize(assume_safety)
        for (int k = 1; k < b->nz - 1; k++) {
            float d = w * wz[k], ex = vx[q + k] - vx[xm + k], ey = vy[q + k] - vy[ym + k], ez = vz[q + k] - vz[q + k - 1], e = l[q + k] * (ex + ey + ez);
            xx[q + k] = u * r->xx[k] + d * (xx[q + k] + e + g[q + k] * ex);
            yy[q + k] = u * r->yy[k] + d * (yy[q + k] + e + g[q + k] * ey);
            zz[q + k] = u * r->zz[k] + d * (zz[q + k] + e + g[q + k] * ez);
            xy[q + k] = u * r->xy[k] + d * (xy[q + k] + gxy[q + k] * (vx[yp + k] - vx[q + k] + vy[xp + k] - vy[q + k]));
            xz[q + k] = u * r->xz[k] + d * (xz[q + k] + gxz[q + k] * (vx[q + k + 1] - vx[q + k] + vz[xp + k] - vz[q + k]));
            yz[q + k] = u * r->yz[k] + d * (yz[q + k] + gyz[q + k] * (vy[q + k + 1] - vy[q + k] + vz[yp + k] - vz[q + k]));
        }
    }
}

static void sheet(Block *b, int kind, int k, float force) {
    for (size_t q = k; q < (size_t)b->nx * b->ny * b->nz; q += b->nz) {
        if (kind == 1) b->vz[q] += b->bz[q] * force; else b->vx[q] += b->bx[q] * force;
    }
}

int main(int c, char **v) {
    if (c != 16) return 2;
    Block main_ = {atoi(v[3]), atoi(v[4]), atoi(v[5]), atoi(v[6])}, thin = {2, 2, atoi(v[5]), atoi(v[6])}, *b = &main_;
    int nx = b->nx, ny = b->ny, nz = b->nz, air = b->air;
    int steps = atoi(v[9]), every = atoi(v[10]), kind = atoi(v[11]), sx = atoi(v[12]), sy = atoi(v[13]), sz = atoi(v[14]), sp = atoi(v[15]);
    float dx = atof(v[7]), dt = atof(v[8]), h = dt / dx;
    size_t n = (size_t)nx * ny * nz;
    unsigned char *a = malloc(n), *flat = calloc(4, nz);
    for (int i = 0; i < 4; i++) memset(flat + (size_t)i * nz, 1, air);
    double m[3];
    float *force = malloc(4 * steps);
    FILE *f = fopen(v[1], "rb");
    if (!f || fread(a, 1, n, f) != n || fread(m, 8, 3, f) != 3 || fread(force, 4, steps, f) != (size_t)steps) return 4;
    fclose(f);
    float mu = m[2] * m[1] * m[1], lam = m[2] * m[0] * m[0] - 2 * mu;
    fill(b, a, lam, mu, m[2], h);
    fill(&thin, flat, lam, mu, m[2], h);
    float *wx = malloc(4 * nx), *wy = malloc(4 * ny), *wz = malloc(4 * nz), one[2] = {1, 1};
    #define EDGE(d) ((d) < sp ? expf(-powf(.012f * (sp - (d)), 2)) : 1)
    for (int i = 0; i < nx; i++) wx[i] = EDGE(i < nx - 1 - i ? i : nx - 1 - i);
    for (int j = 0; j < ny; j++) wy[j] = EDGE(j < ny - 1 - j ? j : ny - 1 - j);
    for (int k = 0; k < nz; k++) wz[k] = EDGE(nz - 1 - k);
    f = fopen(v[2], "wb");
    if (!f) return 5;
    for (int t = 0; t < steps; t++) {
        velocities(&thin, &thin, one, one, wz);
        velocities(b, &thin, wx, wy, wz);
        if (kind) { sheet(&thin, kind, sz, force[t]); sheet(b, kind, sz, force[t]); }
        else { size_t q = AT(sx, sy) + air - 1; b->vz[q] += b->bz[q] * force[t] / (dx * dx); }
        stresses(&thin, &thin, one, one, wz);
        stresses(b, &thin, wx, wy, wz);
        if (t % every == 0) {
            for (int i = 0; i < nx; i++) for (int j = 0; j < ny; j++) fwrite(&b->vz[AT(i, j) + air - 1], 4, 1, f);
            for (int i = 0; i < nx; i++) for (int j = 0; j < ny; j++) fwrite(&b->vx[AT(i, j) + air], 4, 1, f);
            for (int i = 0; i < nx; i++) fwrite(&b->vz[AT(i, ny / 2)], 4, nz, f);
        }
    }
    return fclose(f) ? 6 : 0;
}
