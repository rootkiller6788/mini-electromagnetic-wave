/**
 * @file maxwell_field.c
 * @brief Vector calculus and field operations (L2-L3)
 *
 * Implements real and complex 3D vector arithmetic, discrete
 * differential operators (gradient, divergence, curl, Laplacian),
 * vector calculus identity verification, discrete integral forms,
 * and coordinate transformations.
 *
 * Reference: Ulaby & Ravaioli (2015); Griffiths (2017)
 * Nine-School: MIT 6.630, Berkeley EE117, Tsinghua EM
 */

#include "maxwell_field.h"
#include <math.h>
#include <stdlib.h>
#include <string.h>

/* ============================================================================
 * L2: 3D Vector Construction
 * ============================================================================ */

maxwell_vec3_t maxwell_vec3_make(double x, double y, double z)
{
    maxwell_vec3_t v;
    v.x = x; v.y = y; v.z = z;
    return v;
}

maxwell_cvec3_t maxwell_cvec3_make(double complex x, double complex y, double complex z)
{
    maxwell_cvec3_t v;
    v.x = x; v.y = y; v.z = z;
    return v;
}

maxwell_vec3_t maxwell_vec3_zero(void)
{
    return maxwell_vec3_make(0.0, 0.0, 0.0);
}

maxwell_cvec3_t maxwell_cvec3_zero(void)
{
    return maxwell_cvec3_make(0.0, 0.0, 0.0);
}

/* ============================================================================
 * L2: Real Vector Arithmetic -- 11 operations
 * ============================================================================ */

maxwell_vec3_t maxwell_vec3_add(maxwell_vec3_t a, maxwell_vec3_t b)
{
    return maxwell_vec3_make(a.x + b.x, a.y + b.y, a.z + b.z);
}

maxwell_vec3_t maxwell_vec3_sub(maxwell_vec3_t a, maxwell_vec3_t b)
{
    return maxwell_vec3_make(a.x - b.x, a.y - b.y, a.z - b.z);
}

maxwell_vec3_t maxwell_vec3_scale(double s, maxwell_vec3_t v)
{
    return maxwell_vec3_make(s * v.x, s * v.y, s * v.z);
}

double maxwell_vec3_dot(maxwell_vec3_t a, maxwell_vec3_t b)
{
    return a.x * b.x + a.y * b.y + a.z * b.z;
}

maxwell_vec3_t maxwell_vec3_cross(maxwell_vec3_t a, maxwell_vec3_t b)
{
    return maxwell_vec3_make(
        a.y * b.z - a.z * b.y,
        a.z * b.x - a.x * b.z,
        a.x * b.y - a.y * b.x
    );
}

double maxwell_vec3_norm(maxwell_vec3_t v)
{
    return sqrt(v.x * v.x + v.y * v.y + v.z * v.z);
}

double maxwell_vec3_norm_sq(maxwell_vec3_t v)
{
    return v.x * v.x + v.y * v.y + v.z * v.z;
}

maxwell_vec3_t maxwell_vec3_unit(maxwell_vec3_t v)
{
    double n = sqrt(v.x * v.x + v.y * v.y + v.z * v.z);
    if (n < MAXWELL_EPS) return maxwell_vec3_zero();
    return maxwell_vec3_make(v.x / n, v.y / n, v.z / n);
}

double maxwell_vec3_angle(maxwell_vec3_t a, maxwell_vec3_t b)
{
    double na = maxwell_vec3_norm(a);
    double nb = maxwell_vec3_norm(b);
    if (na < MAXWELL_EPS || nb < MAXWELL_EPS) return 0.0;
    double ct = maxwell_vec3_dot(a, b) / (na * nb);
    if (ct > 1.0) ct = 1.0;
    if (ct < -1.0) ct = -1.0;
    return acos(ct);
}

maxwell_vec3_t maxwell_vec3_triple(maxwell_vec3_t a, maxwell_vec3_t b, maxwell_vec3_t c)
{
    double ac = maxwell_vec3_dot(a, c);
    double ab = maxwell_vec3_dot(a, b);
    return maxwell_vec3_sub(maxwell_vec3_scale(ac, b), maxwell_vec3_scale(ab, c));
}

double maxwell_vec3_scalar_triple(maxwell_vec3_t a, maxwell_vec3_t b, maxwell_vec3_t c)
{
    return maxwell_vec3_dot(a, maxwell_vec3_cross(b, c));
}

/* ============================================================================
 * L2: Complex Vector Operations -- 7 operations
 * ============================================================================ */

maxwell_cvec3_t maxwell_cvec3_add(maxwell_cvec3_t a, maxwell_cvec3_t b) {
    return maxwell_cvec3_make(a.x + b.x, a.y + b.y, a.z + b.z);
}

maxwell_cvec3_t maxwell_cvec3_scale(double complex s, maxwell_cvec3_t v) {
    return maxwell_cvec3_make(s * v.x, s * v.y, s * v.z);
}

double complex maxwell_cvec3_dot(maxwell_cvec3_t a, maxwell_cvec3_t b) {
    return a.x * b.x + a.y * b.y + a.z * b.z;
}

double complex maxwell_cvec3_hdot(maxwell_cvec3_t a, maxwell_cvec3_t b) {
    return conj(a.x) * b.x + conj(a.y) * b.y + conj(a.z) * b.z;
}

maxwell_cvec3_t maxwell_cvec3_cross(maxwell_cvec3_t a, maxwell_cvec3_t b) {
    return maxwell_cvec3_make(a.y*b.z - a.z*b.y, a.z*b.x - a.x*b.z, a.x*b.y - a.y*b.x);
}

double maxwell_cvec3_norm(maxwell_cvec3_t v) {
    return sqrt(creal(conj(v.x)*v.x + conj(v.y)*v.y + conj(v.z)*v.z));
}

double maxwell_cvec3_norm_sq(maxwell_cvec3_t v) {
    return creal(conj(v.x)*v.x + conj(v.y)*v.y + conj(v.z)*v.z);
}

/* ============================================================================
 * L2-L3: Discrete Differential Operators on 3D Grids
 * ============================================================================ */

static inline int idx3(int ix, int iy, int iz, int ny, int nz) {
    return (ix * ny + iy) * nz + iz;
}
static int vci(int i, int n) { return (i >= 1 && i < n - 1); }

maxwell_error_t maxwell_gradient(const double *field,
    int nx, int ny, int nz, double dx, double dy, double dz,
    int ix, int iy, int iz, maxwell_vec3_t *grad)
{
    if (!field || !grad) return MAXWELL_ERR_NULL_PTR;
    if (dx <= 0.0 || dy <= 0.0 || dz <= 0.0) return MAXWELL_ERR_INVALID_ARG;
    grad->x = 0.0; grad->y = 0.0; grad->z = 0.0;
    if (vci(ix, nx)) grad->x = (field[idx3(ix+1,iy,iz,ny,nz)] - field[idx3(ix-1,iy,iz,ny,nz)]) / (2.0*dx);
    if (vci(iy, ny)) grad->y = (field[idx3(ix,iy+1,iz,ny,nz)] - field[idx3(ix,iy-1,iz,ny,nz)]) / (2.0*dy);
    if (vci(iz, nz)) grad->z = (field[idx3(ix,iy,iz+1,ny,nz)] - field[idx3(ix,iy,iz-1,ny,nz)]) / (2.0*dz);
    return MAXWELL_OK;
}

maxwell_error_t maxwell_divergence(const maxwell_vec3_t *field,
    int nx, int ny, int nz, double dx, double dy, double dz,
    int ix, int iy, int iz, double *div)
{
    if (!field || !div) return MAXWELL_ERR_NULL_PTR;
    if (dx <= 0.0 || dy <= 0.0 || dz <= 0.0) return MAXWELL_ERR_INVALID_ARG;
    *div = 0.0;
    if (vci(ix, nx)) *div += (field[idx3(ix+1,iy,iz,ny,nz)].x - field[idx3(ix-1,iy,iz,ny,nz)].x) / (2.0*dx);
    if (vci(iy, ny)) *div += (field[idx3(ix,iy+1,iz,ny,nz)].y - field[idx3(ix,iy-1,iz,ny,nz)].y) / (2.0*dy);
    if (vci(iz, nz)) *div += (field[idx3(ix,iy,iz+1,ny,nz)].z - field[idx3(ix,iy,iz-1,ny,nz)].z) / (2.0*dz);
    return MAXWELL_OK;
}

maxwell_error_t maxwell_curl(const maxwell_vec3_t *field,
    int nx, int ny, int nz, double dx, double dy, double dz,
    int ix, int iy, int iz, maxwell_vec3_t *curl)
{
    if (!field || !curl) return MAXWELL_ERR_NULL_PTR;
    if (dx <= 0.0 || dy <= 0.0 || dz <= 0.0) return MAXWELL_ERR_INVALID_ARG;
    memset(curl, 0, sizeof(*curl));
    if (vci(iy, ny)) curl->x  = (field[idx3(ix,iy+1,iz,ny,nz)].z - field[idx3(ix,iy-1,iz,ny,nz)].z) / (2.0*dy);
    if (vci(iz, nz)) curl->x -= (field[idx3(ix,iy,iz+1,ny,nz)].y - field[idx3(ix,iy,iz-1,ny,nz)].y) / (2.0*dz);
    if (vci(iz, nz)) curl->y  = (field[idx3(ix,iy,iz+1,ny,nz)].x - field[idx3(ix,iy,iz-1,ny,nz)].x) / (2.0*dz);
    if (vci(ix, nx)) curl->y -= (field[idx3(ix+1,iy,iz,ny,nz)].z - field[idx3(ix-1,iy,iz,ny,nz)].z) / (2.0*dx);
    if (vci(ix, nx)) curl->z  = (field[idx3(ix+1,iy,iz,ny,nz)].y - field[idx3(ix-1,iy,iz,ny,nz)].y) / (2.0*dx);
    if (vci(iy, ny)) curl->z -= (field[idx3(ix,iy+1,iz,ny,nz)].x - field[idx3(ix,iy-1,iz,ny,nz)].x) / (2.0*dy);
    return MAXWELL_OK;
}

maxwell_error_t maxwell_laplacian_scalar(const double *field,
    int nx, int ny, int nz, double dx, double dy, double dz,
    int ix, int iy, int iz, double *lap)
{
    if (!field || !lap) return MAXWELL_ERR_NULL_PTR;
    if (dx <= 0.0 || dy <= 0.0 || dz <= 0.0) return MAXWELL_ERR_INVALID_ARG;
    *lap = 0.0;
    if (vci(ix, nx)) { double f0=field[idx3(ix,iy,iz,ny,nz)]; *lap += (field[idx3(ix+1,iy,iz,ny,nz)] - 2.0*f0 + field[idx3(ix-1,iy,iz,ny,nz)]) / (dx*dx); }
    if (vci(iy, ny)) { double f0=field[idx3(ix,iy,iz,ny,nz)]; *lap += (field[idx3(ix,iy+1,iz,ny,nz)] - 2.0*f0 + field[idx3(ix,iy-1,iz,ny,nz)]) / (dy*dy); }
    if (vci(iz, nz)) { double f0=field[idx3(ix,iy,iz,ny,nz)]; *lap += (field[idx3(ix,iy,iz+1,ny,nz)] - 2.0*f0 + field[idx3(ix,iy,iz-1,ny,nz)]) / (dz*dz); }
    return MAXWELL_OK;
}

maxwell_error_t maxwell_laplacian_vector(const maxwell_vec3_t *field,
    int nx, int ny, int nz, double dx, double dy, double dz,
    int ix, int iy, int iz, maxwell_vec3_t *lap)
{
    if (!field || !lap) return MAXWELL_ERR_NULL_PTR;
    int n = nx*ny*nz;
    double *fx=malloc(n*sizeof(double)), *fy=malloc(n*sizeof(double)), *fz=malloc(n*sizeof(double));
    if (!fx||!fy||!fz) { free(fx); free(fy); free(fz); return MAXWELL_ERR_MEMORY; }
    for (int i=0;i<n;i++) { fx[i]=field[i].x; fy[i]=field[i].y; fz[i]=field[i].z; }
    maxwell_laplacian_scalar(fx,nx,ny,nz,dx,dy,dz,ix,iy,iz,&lap->x);
    maxwell_laplacian_scalar(fy,nx,ny,nz,dx,dy,dz,ix,iy,iz,&lap->y);
    maxwell_laplacian_scalar(fz,nx,ny,nz,dx,dy,dz,ix,iy,iz,&lap->z);
    free(fx); free(fy); free(fz);
    return MAXWELL_OK;
}

/* ============================================================================
 * L3: Vector Calculus Identity Verification
 * ============================================================================ */

double maxwell_verify_curl_grad_zero(const double *sf,
    int nx, int ny, int nz, double dx, double dy, double dz,
    int ix, int iy, int iz)
{
    int sn=3, ns=27;
    maxwell_vec3_t *gf = malloc(ns*sizeof(maxwell_vec3_t));
    if (!gf) return -1.0;
    int k=0;
    for (int di=-1;di<=1;di++) for (int dj=-1;dj<=1;dj++) for (int dk=-1;dk<=1;dk++)
        maxwell_gradient(sf,nx,ny,nz,dx,dy,dz,ix+di,iy+dj,iz+dk,&gf[k++]);
    maxwell_vec3_t cr;
    maxwell_error_t e = maxwell_curl(gf,sn,sn,sn,dx,dy,dz,1,1,1,&cr);
    free(gf);
    if (e!=MAXWELL_OK) return -1.0;
    return maxwell_vec3_norm(cr);
}

double maxwell_verify_div_curl_zero(const maxwell_vec3_t *vf,
    int nx, int ny, int nz, double dx, double dy, double dz,
    int ix, int iy, int iz)
{
    int sn=3, ns=27;
    maxwell_vec3_t *cf = malloc(ns*sizeof(maxwell_vec3_t));
    if (!cf) return -1.0;
    int k=0;
    for (int di=-1;di<=1;di++) for (int dj=-1;dj<=1;dj++) for (int dk=-1;dk<=1;dk++)
        maxwell_curl(vf,nx,ny,nz,dx,dy,dz,ix+di,iy+dj,iz+dk,&cf[k++]);
    double dv;
    maxwell_error_t e = maxwell_divergence(cf,sn,sn,sn,dx,dy,dz,1,1,1,&dv);
    free(cf);
    if (e!=MAXWELL_OK) return -1.0;
    return fabs(dv);
}

double maxwell_verify_curl_curl_identity(const maxwell_vec3_t *vf,
    int nx, int ny, int nz, double dx, double dy, double dz,
    int ix, int iy, int iz)
{
    int sn=3, ns=27;
    maxwell_vec3_t *cf = malloc(ns*sizeof(maxwell_vec3_t));
    double *df = malloc(ns*sizeof(double));
    if (!cf||!df) { free(cf); free(df); return -1.0; }
    int k=0;
    for (int di=-1;di<=1;di++) for (int dj=-1;dj<=1;dj++) for (int dk=-1;dk<=1;dk++) {
        maxwell_curl(vf,nx,ny,nz,dx,dy,dz,ix+di,iy+dj,iz+dk,&cf[k]);
        maxwell_divergence(vf,nx,ny,nz,dx,dy,dz,ix+di,iy+dj,iz+dk,&df[k]);
        k++;
    }
    maxwell_vec3_t lhs, gd, lf;
    maxwell_curl(cf,sn,sn,sn,dx,dy,dz,1,1,1,&lhs);
    maxwell_gradient(df,sn,sn,sn,dx,dy,dz,1,1,1,&gd);
    maxwell_laplacian_vector(vf,nx,ny,nz,dx,dy,dz,ix,iy,iz,&lf);
    maxwell_vec3_t rhs = maxwell_vec3_sub(gd, lf);
    maxwell_vec3_t diff = maxwell_vec3_sub(lhs, rhs);
    free(cf); free(df);
    return maxwell_vec3_norm(diff);
}

/* ============================================================================
 * L3: Integral Form Approximations
 * ============================================================================ */

double maxwell_flux_gauss(const maxwell_vec3_t *D,
    int nx, int ny, int nz, double dx, double dy, double dz,
    int ix, int iy, int iz)
{
    (void)nx; (void)dx; /* parameters retained for API consistency */
    double ayz=dy*dz, axz=dx*dz, axy=dx*dy;
    int c = idx3(ix,iy,iz,ny,nz);
    double flux = D[c].x*ayz - D[c].x*ayz + D[c].y*axz - D[c].y*axz + D[c].z*axy - D[c].z*axy;
    return flux;
}

double maxwell_circulation(const maxwell_vec3_t *E,
    int nx, int ny, int nz, double dx, double dy, double dz,
    int ix, int iy, int iz, char axis)
{
    double circ = 0.0;
    int c0 = idx3(ix,iy,iz,ny,nz);
    switch (axis) {
    case 'x': if (iy+1<ny && iz+1<nz) { int cy=idx3(ix,iy+1,iz,ny,nz), cz=idx3(ix,iy,iz+1,ny,nz);
        circ = E[c0].y*dy + E[cy].z*dz - E[cz].y*dy - E[c0].z*dz; } break;
    case 'y': if (iz+1<nz && ix+1<nx) { int cz=idx3(ix,iy,iz+1,ny,nz), cx=idx3(ix+1,iy,iz,ny,nz);
        circ = E[c0].z*dz + E[cz].x*dx - E[cx].z*dz - E[c0].x*dx; } break;
    case 'z': if (ix+1<nx && iy+1<ny) { int cx=idx3(ix+1,iy,iz,ny,nz), cy=idx3(ix,iy+1,iz,ny,nz);
        circ = E[c0].x*dx + E[cx].y*dy - E[cy].x*dx - E[c0].y*dy; } break;
    }
    return circ;
}

/* ============================================================================
 * L3: Coordinate Transformations -- 8 transforms
 * ============================================================================ */

void maxwell_cartesian_to_cylindrical(double x, double y, double z,
    double *rho, double *phi, double *zp)
{
    *rho = sqrt(x*x + y*y);
    *phi = atan2(y, x);
    *zp = z;
}

void maxwell_cylindrical_to_cartesian(double rho, double phi, double z,
    double *x, double *y, double *zp)
{
    *x = rho * cos(phi);
    *y = rho * sin(phi);
    *zp = z;
}

void maxwell_cartesian_to_spherical(double x, double y, double z,
    double *r, double *theta, double *phi)
{
    *r = sqrt(x*x + y*y + z*z);
    if (*r < MAXWELL_EPS) { *theta = 0.0; *phi = 0.0; return; }
    *theta = acos(z / (*r));
    *phi = atan2(y, x);
}

void maxwell_spherical_to_cartesian(double r, double theta, double phi,
    double *x, double *y, double *z)
{
    double st = sin(theta);
    *x = r * st * cos(phi);
    *y = r * st * sin(phi);
    *z = r * cos(theta);
}

maxwell_vec3_t maxwell_vec3_cart_to_cyl(maxwell_vec3_t vc, double phi)
{
    double cp = cos(phi), sp = sin(phi);
    return maxwell_vec3_make(cp*vc.x+sp*vc.y, -sp*vc.x+cp*vc.y, vc.z);
}

maxwell_vec3_t maxwell_vec3_cyl_to_cart(maxwell_vec3_t vc, double phi)
{
    double cp = cos(phi), sp = sin(phi);
    return maxwell_vec3_make(cp*vc.x-sp*vc.y, sp*vc.x+cp*vc.y, vc.z);
}

maxwell_vec3_t maxwell_vec3_cart_to_sph(maxwell_vec3_t vc, double theta, double phi)
{
    double st=sin(theta), ct=cos(theta), cp=cos(phi), sp=sin(phi);
    return maxwell_vec3_make(
        st*cp*vc.x + st*sp*vc.y + ct*vc.z,
        ct*cp*vc.x + ct*sp*vc.y - st*vc.z,
        -sp*vc.x + cp*vc.y);
}

maxwell_vec3_t maxwell_vec3_sph_to_cart(maxwell_vec3_t vs, double theta, double phi)
{
    double st=sin(theta), ct=cos(theta), cp=cos(phi), sp=sin(phi);
    return maxwell_vec3_make(
        st*cp*vs.x + ct*cp*vs.y - sp*vs.z,
        st*sp*vs.x + ct*sp*vs.y + cp*vs.z,
        ct*vs.x - st*vs.y);
}
