// C Ray Tracer — single-file project
// Build (Linux/macOS):   gcc -O2 -std=c11 -o raytracer raytracer.c -lm
// Build (Windows, MinGW): gcc -O2 -std=c11 -o raytracer.exe raytracer.c -lm
// Run:                    ./raytracer 800 450 64 50 output.ppm
// Output:                 ASCII PPM image (P3)
//
// Features:
//  - Path tracing with diffuse/metal/glass materials
//  - Anti-aliasing, gamma correction
//  - Thin-lens camera (depth of field)
//  - Simple random-number generator (xorshift64*)
//  - Configurable image size / samples / max depth via CLI
//
// This follows the spirit of "Ray Tracing in One Weekend" but written from scratch in C.
//Needs to have a Lib.
//Raytracing API needed for it to run on arch and linux
//demo comple
:ted

#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <math.h>
#include <float.h>
#include <time.h>
#include <string.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

// ---------------- RNG (xorshift64*) -----------------
static uint64_t rng_state;
static inline void rng_seed(uint64_t s) {
    if (s == 0) s = 0xdeadbeefcafebabeULL;
    rng_state = s;
}
static inline uint64_t xorshift64star(void) {
    uint64_t x = rng_state;
    x ^= x >> 12;
    x ^= x << 25;
    x ^= x >> 27;
    rng_state = x;
    return x * 2685821657736338717ULL;
}
static inline double rand01(void) {
    return (xorshift64star() >> 11) * (1.0/9007199254740992.0); // 53-bit / 2^53
}
static inline double rand_range(double a, double b) { return a + (b - a) * rand01(); }

// ---------------- Vec3 -----------------
typedef struct { double x, y, z; } vec3;
static inline vec3 v3(double x,double y,double z){ vec3 v={x,y,z}; return v; }
static inline vec3 vadd(vec3 a, vec3 b){ return v3(a.x+b.x, a.y+b.y, a.z+b.z);} 
static inline vec3 vsub(vec3 a, vec3 b){ return v3(a.x-b.x, a.y-b.y, a.z-b.z);} 
static inline vec3 vmul(vec3 a, vec3 b){ return v3(a.x*b.x, a.y*b.y, a.z*b.z);} // hadamard
static inline vec3 smul(vec3 a, double t){ return v3(a.x*t, a.y*t, a.z*t);} 
static inline vec3 sdiv(vec3 a, double t){ return smul(a, 1.0/t);} 
static inline double dotv(vec3 a, vec3 b){ return a.x*b.x + a.y*b.y + a.z*b.z;} 
static inline vec3 cross(vec3 a, vec3 b){
    return v3(a.y*b.z - a.z*b.y, a.z*b.x - a.x*b.z, a.x*b.y - a.y*b.x);
}
static inline double length(vec3 a){ return sqrt(dotv(a,a)); }
static inline vec3 norm(vec3 a){ double L=length(a); return (L>0)? sdiv(a,L): a; }
static inline int near_zero(vec3 a){ const double s=1e-12; return fabs(a.x)<s && fabs(a.y)<s && fabs(a.z)<s; }

static vec3 random_in_unit_sphere(){
    while(1){
        vec3 p = v3(rand_range(-1,1), rand_range(-1,1), rand_range(-1,1));
        if (dotv(p,p) >= 1) continue; return p;
    }
}
static vec3 random_unit_vector(){ return norm(random_in_unit_sphere()); }
static vec3 reflect(vec3 v, vec3 n){ return vsub(v, smul(n, 2.0*dotv(v,n))); }
static int refract(vec3 v, vec3 n, double etai_over_etat, vec3* refracted){
    vec3 uv = norm(v);
    double cos_theta = fmin(dotv(smul(uv,-1), n), 1.0);
    vec3 r_out_perp = smul(vadd(uv, smul(n, cos_theta)), etai_over_etat);
    double k = 1.0 - dotv(r_out_perp, r_out_perp);
    if (k < 0) return 0;
    vec3 r_out_parallel = smul(n, -sqrt(k));
    *refracted = vadd(r_out_perp, r_out_parallel);
    return 1;
}
static double schlick(double cosine, double ref_idx){
    double r0 = (1-ref_idx) / (1+ref_idx);
    r0 = r0*r0;
    return r0 + (1-r0)*pow(1-cosine,5);
}

// ---------------- Rays -----------------
typedef struct { vec3 orig, dir; } ray;
static inline vec3 at(ray r, double t){ return vadd(r.orig, smul(r.dir, t)); }

// ---------------- Hittables -----------------
typedef struct material material; // forward

typedef struct {
    vec3 p;
    vec3 normal;
    double t;
    int front_face;
    const material* mat;
} hit_record;

static inline void set_face_normal(hit_record* rec, ray r, vec3 outward_normal){
    rec->front_face = dotv(r.dir, outward_normal) < 0;
    rec->normal = rec->front_face ? outward_normal : smul(outward_normal, -1);
}

typedef struct {
    vec3 center; double radius; const material* mat;
} sphere;

typedef struct {
    const sphere* objs; int count;
} world;

static int hit_sphere(const sphere* s, ray r, double tmin, double tmax, hit_record* rec){
    vec3 oc = vsub(r.orig, s->center);
    double a = dotv(r.dir, r.dir);
    double half_b = dotv(oc, r.dir);
    double c = dotv(oc, oc) - s->radius*s->radius;
    double disc = half_b*half_b - a*c;
    if (disc < 0) return 0;
    double sqrtd = sqrt(disc);
    double root = (-half_b - sqrtd) / a;
    if (root < tmin || root > tmax){
        root = (-half_b + sqrtd) / a;
        if (root < tmin || root > tmax) return 0;
    }
    rec->t = root;
    rec->p = at(r, root);
    vec3 outward_normal = sdiv(vsub(rec->p, s->center), s->radius);
    set_face_normal(rec, r, outward_normal);
    rec->mat = s->mat;
    return 1;
}

static int hit_world(const world* w, ray r, double tmin, double tmax, hit_record* rec){
    hit_record tmp; int hit_any = 0; double closest = tmax;
    for (int i=0;i<w->count;i++){
        if (hit_sphere(&w->objs[i], r, tmin, closest, &tmp)){
            hit_any = 1; closest = tmp.t; *rec = tmp;
        }
    }
    return hit_any;
}

// ---------------- Materials -----------------
typedef enum { LAMBERTIAN=0, METAL=1, DIELECTRIC=2, EMISSIVE=3 } mat_type;
struct material {
    mat_type type;
    vec3 albedo;   // base color or emission color
    double fuzz;   // for METAL only [0..1]
    double ior;    // for DIELECTRIC (index of refraction)
    double emit;   // emission strength for EMISSIVE
};

static vec3 emitted(const material* m){
    if (m->type == EMISSIVE) return smul(m->albedo, m->emit);
    return v3(0,0,0);
}

static int scatter(const material* m, ray r_in, const hit_record* rec, vec3* attenuation, ray* scattered){
    if (m->type == LAMBERTIAN){
        vec3 dir = vadd(rec->normal, random_unit_vector());
        if (near_zero(dir)) dir = rec->normal;
        *scattered = (ray){ rec->p, dir };
        *attenuation = m->albedo;
        return 1;
    } else if (m->type == METAL){
        vec3 reflected = reflect(norm(r_in.dir), rec->normal);
        vec3 dir = vadd(reflected, smul(random_in_unit_sphere(), m->fuzz));
        *scattered = (ray){ rec->p, dir };
        *attenuation = m->albedo;
        return (dotv(scattered->dir, rec->normal) > 0);
    } else if (m->type == DIELECTRIC){
        *attenuation = v3(1,1,1);
        double refraction_ratio = rec->front_face ? (1.0/m->ior) : m->ior;
        vec3 unit_dir = norm(r_in.dir);
        double cos_theta = fmin(dotv(smul(unit_dir,-1), rec->normal), 1.0);
        double sin_theta = sqrt(1.0 - cos_theta*cos_theta);
        int cannot_refract = refraction_ratio * sin_theta > 1.0;
        vec3 direction;
        if (cannot_refract || schlick(cos_theta, refraction_ratio) > rand01()){
            direction = reflect(unit_dir, rec->normal);
        } else {
            refract(unit_dir, rec->normal, refraction_ratio, &direction);
        }
        *scattered = (ray){ rec->p, direction };
        return 1;
    } else if (m->type == EMISSIVE){
        return 0; // light sources do not scatter
    }
    return 0;
}

// ---------------- Camera -----------------
typedef struct {
    vec3 origin;
    vec3 llc; // lower-left corner
    vec3 horizontal;
    vec3 vertical;
    vec3 u,v,w;   // camera basis
    double lens_radius;
} camera;

static camera make_camera(vec3 lookfrom, vec3 lookat, vec3 vup, double vfov_deg, double aspect, double aperture, double focus_dist){
    double theta = vfov_deg * M_PI/180.0;
    double h = tan(theta/2);
    double viewport_height = 2.0 * h;
    double viewport_width = aspect * viewport_height;

    vec3 w = norm(vsub(lookfrom, lookat));
    vec3 u = norm(cross(vup, w));
    vec3 v = cross(w, u);

    vec3 origin = lookfrom;
    vec3 horizontal = smul(u, focus_dist * viewport_width);
    vec3 vertical   = smul(v, focus_dist * viewport_height);
    vec3 llc = vsub(vsub(vsub(origin, sdiv(horizontal,2)), sdiv(vertical,2)), smul(w, focus_dist));

    camera cam = { origin, llc, horizontal, vertical, u, v, w, aperture*0.5 };
    return cam;
}

static vec3 random_in_unit_disk(){
    while(1){
        vec3 p = v3(rand_range(-1,1), rand_range(-1,1), 0);
        if (dotv(p,p) >= 1) continue; return p;
    }
}

static ray get_ray(const camera* cam, double s, double t){
    vec3 rd = smul(random_in_unit_disk(), cam->lens_radius);
    vec3 offset = vadd(smul(cam->u, rd.x), smul(cam->v, rd.y));
    vec3 dir = vadd(vadd(cam->llc, vadd(smul(cam->horizontal, s), smul(cam->vertical, t))), smul(smul(cam->w, -1), 0));
    dir = vsub(dir, vadd(cam->origin, offset));
    return (ray){ vadd(cam->origin, offset), dir };
}

// ---------------- Scene & Rendering -----------------
static vec3 ray_color(ray r, const world* w, int depth){
    if (depth <= 0) return v3(0,0,0);
    hit_record rec;
    if (hit_world(w, r, 0.001, DBL_MAX, &rec)){
        vec3 emit = emitted(rec.mat);
        vec3 attenuation; ray scattered;
        if (scatter(rec.mat, r, &rec, &attenuation, &scattered)){
            vec3 c = ray_color(scattered, w, depth-1);
            return vadd(emit, vmul(attenuation, c));
        }
        return emit; // absorbed
    }
    // background gradient
    vec3 unit = norm(r.dir);
    double t = 0.5*(unit.y + 1.0);
    return vadd(smul(v3(1,1,1), (1.0 - t)), smul(v3(0.5,0.7,1.0), t));
}

static double clampd(double x, double a, double b){ if(x<a) return a; if(x>b) return b; return x; }

static void write_color(FILE* f, vec3 c, int spp){
    // gamma 2.0
    double r = c.x, g = c.y, b = c.z;
    double scale = 1.0 / spp;
    r = sqrt(r * scale);
    g = sqrt(g * scale);
    b = sqrt(b * scale);
    int ir = (int)(256 * clampd(r, 0.0, 0.999));
    int ig = (int)(256 * clampd(g, 0.0, 0.999));
    int ib = (int)(256 * clampd(b, 0.0, 0.999));
    fprintf(f, "%d %d %d\n", ir, ig, ib);
}

// Helper to create materials
static material make_lambert(vec3 albedo){ material m={LAMBERTIAN,albedo,0,1.0,0}; return m; }
static material make_metal(vec3 albedo, double fuzz){ if(fuzz>1)fuzz=1; material m={METAL,albedo,fuzz,1.0,0}; return m; }
static material make_glass(double ior){ material m={DIELECTRIC,v3(1,1,1),0,ior,0}; return m; }
static material make_light(vec3 color, double strength){ material m={EMISSIVE,color,0,1.0,strength}; return m; }

// Build a demo scene
static void build_demo_scene(sphere** out_objs, int* out_count, material** out_mats, int* out_mcount){
    // Allocate materials
    int mcount = 8;
    material* mats = (material*)malloc(sizeof(material)*mcount);
    mats[0] = make_lambert(v3(0.8, 0.8, 0.0));         // ground-ish
    mats[1] = make_lambert(v3(0.1, 0.2, 0.5));         // blue diffuse
    mats[2] = make_metal   (v3(0.8, 0.6, 0.2), 0.05);  // gold-ish metal
    mats[3] = make_glass   (1.5);                      // glass
    mats[4] = make_lambert(v3(0.8, 0.3, 0.3));         // red diffuse
    mats[5] = make_metal   (v3(0.8, 0.8, 0.8), 0.0);   // mirror
    mats[6] = make_light   (v3(1.0, 0.95, 0.8), 4.0);  // warm light
    mats[7] = make_lambert(v3(0.2, 0.8, 0.2));         // green diffuse

    // Spheres
    int count = 8;
    sphere* objs = (sphere*)malloc(sizeof(sphere)*count);
    // ground large sphere
    objs[0] = (sphere){ v3(0,-1000,0), 1000, &mats[0] };

    // main trio
    objs[1] = (sphere){ v3(-1.2, 0.5, -1.0), 0.5, &mats[1] };
    objs[2] = (sphere){ v3( 0.9, 0.5, -1.2), 0.5, &mats[2] };
    objs[3] = (sphere){ v3( 0.0, 0.5, -0.1), 0.5, &mats[3] };

    // small decor
    objs[4] = (sphere){ v3(-2.0, 0.35, -1.8), 0.35, &mats[4] };
    objs[5] = (sphere){ v3( 2.0, 0.35, -1.6), 0.35, &mats[5] };

    // emissive light (small sphere overhead)
    objs[6] = (sphere){ v3(0.0, 3.5, -1.0), 0.6, &mats[6] };

    // another diffuse
    objs[7] = (sphere){ v3( -0.6, 0.25, -2.4), 0.25, &mats[7] };

    *out_objs = objs; *out_count = count; *out_mats = mats; *out_mcount = mcount;
}

int main(int argc, char** argv){
    // Defaults
    int image_width  = 600;
    int image_height = 338; // ~16:9
    int samples_per_pixel = 64;
    int max_depth = 50;
    const char* outpath = "output.ppm";

    if (argc >= 3){ image_width = atoi(argv[1]); image_height = atoi(argv[2]); }
    if (argc >= 4){ samples_per_pixel = atoi(argv[3]); }
    if (argc >= 5){ max_depth = atoi(argv[4]); }
    if (argc >= 6){ outpath = argv[5]; }

    // Seed RNG
    uint64_t seed = ((uint64_t)time(NULL) << 32) ^ (uint64_t)clock();
    rng_seed(seed);

    // World
    sphere* objs = NULL; int count = 0; material* mats=NULL; int mcount=0;
    build_demo_scene(&objs, &count, &mats, &mcount);
    world w = { objs, count };

    // Camera
    vec3 lookfrom = v3(3.0, 1.5, 3.0);
    vec3 lookat   = v3(0.0, 0.4, -1.0);
    vec3 vup      = v3(0,1,0);
    double aspect = (double)image_width / (double)image_height;
    double dist_to_focus = length(vsub(lookfrom, lookat));
    double aperture = 0.05; // try 0 for pinhole
    camera cam = make_camera(lookfrom, lookat, vup, 40.0, aspect, aperture, dist_to_focus);

    // Output file
    FILE* f = fopen(outpath, "w");
    if (!f){ fprintf(stderr, "Failed to open %s for writing\n", outpath); return 1; }
    fprintf(f, "P3\n%d %d\n255\n", image_width, image_height);

    // Render
    for (int j = image_height-1; j >= 0; --j){
        fprintf(stderr, "Row %d/%d\r", image_height-1-j, image_height-1);
        for (int i = 0; i < image_width; ++i){
            vec3 pixel = v3(0,0,0);
            for (int s = 0; s < samples_per_pixel; ++s){
                double u = ( (double)i + rand01() ) / (image_width - 1);
                double v = ( (double)j + rand01() ) / (image_height - 1);
                ray r = get_ray(&cam, u, v);
                pixel = vadd(pixel, ray_color(r, &w, max_depth));
            }
            write_color(f, pixel, samples_per_pixel);
        }
    }
    fprintf(stderr, "\nDone. Wrote %s\n", outpath);

    fclose(f);
    free(objs); free(mats);
    return 0;
}

