/* Exercise read_grd and the same nearest-node lookup used by isAboveTopo. */
#include "velmod.h"

/* Required by the unrelated layer/polygon routines in velmod.c. */
double cPI;
int prog_mode_3d;
void nll_puterr(const char *message) {
    fprintf(stderr, "%s\n", message);
}

int main(int argc, char **argv) {
    struct surface *s = &model_surface[0];
    if (argc != 3)
        return 2;
    snprintf(s->grd_file, sizeof(s->grd_file), "%s", argv[1]);
    if (read_grd(s, 0) < 0)
        return 1;

    int pixel = atoi(argv[2]);
    /* Rows run north to south. At (0.75, 0.75) the nearest gridline
       node is (1, 1), but the containing pixel is the southwest one. */
    double z = get_surface_z(0, 0.75, 0.75);
    int ok = s->hdr->nx == 2 && s->hdr->ny == 2 &&
             s->hdr->node_offset == pixel &&
             s->hdr->z_min == -1500 && s->hdr->z_max == 700 &&
             z == (pixel ? -1500 : 700);
    printf("%s: offset=%d min=%g max=%g z=%g\n", argv[1],
           s->hdr->node_offset, s->hdr->z_min, s->hdr->z_max, z);
    free_surface(s);
    if (!pixel) {
        /* GMT grd2xyz -ZTLd: doubles, top left first, rows north to south. */
        const double values[] = {-200, 700, -1500, -300};
        FILE *fp = fopen("topo.bin", "wb");
        if (!fp || fwrite(values, sizeof(double), 4, fp) != 4 || fclose(fp))
            return 2;
        snprintf(s->grd_file, sizeof(s->grd_file), "topo.bin");
        if (read_grd(s, 0) < 0)
            return 1;
        ok = ok && s->isHdrBinaryPair && get_surface_z(0, 0.75, 0.75) == z
                && get_surface_z(0, 0.0, 0.0) == -1500;
        free_surface(s);
    }
    return ok ? 0 : 1;
}
