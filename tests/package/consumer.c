/*
 * Smoke test of an installed pink26 C library (workflow c-library.yml).
 *
 * Built against the installed headers and static library only, as a user of
 * the library would:
 *   cc consumer.c -I<prefix>/include <prefix>/lib/libpink26.a -lm
 * Two basins at level 10 separated by a pass at level 100, in a 5 x 7 image at
 * level 200: the topological watershed keeps both minima and the pass value.
 * Exits with 0 on success, 1 otherwise.
 */
#include <pink26/image.h>
#include <pink26/status.h>
#include <pink26/watershed.h>
#include <stdint.h>
#include <stdio.h>

enum { ROWS = 5, COLUMNS = 7 };

int main(void)
{
    uint8_t pixels[ROWS * COLUMNS] = {
        200, 200, 200, 200, 200, 200, 200, /* */
        200, 10,  10,  100, 10,  10,  200, /* */
        200, 10,  10,  100, 10,  10,  200, /* */
        200, 10,  10,  100, 10,  10,  200, /* */
        200, 200, 200, 200, 200, 200, 200,
    };
    const p26_index shape[2] = {ROWS, COLUMNS};
    p26_image *image = NULL;
    p26_image *result = NULL;

    p26_status status = p26_image_wrap(2, shape, P26_U8, pixels, &image);
    if (status == P26_OK)
        status = p26_topological_watershed(image, 4, &result);
    if (status != P26_OK) {
        fprintf(stderr, "pink26 error %s: %s\n", p26_status_name(status), p26_last_error());
        p26_image_free(image);
        return 1;
    }

    const uint8_t *out = result->data;
    const int pass_kept = out[2 * COLUMNS + 3] == 100;
    const int minima_kept = out[2 * COLUMNS + 1] == 10 && out[2 * COLUMNS + 5] == 10;
    p26_image_free(result);
    p26_image_free(image);
    if (!pass_kept || !minima_kept) {
        fprintf(stderr, "unexpected watershed result\n");
        return 1;
    }
    printf("pink26 C library: OK\n");
    return 0;
}
