/* Display the original CLI's verbose plan on an independently enumerated
   accepting witness. Used only for metadata; never use for frequency trials.
   On this machine a4_uniform draws one native 64-bit limb per coordinate. */
#include <errno.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static const char *remaining;

static void check_consumed(void)
{
    if (remaining && *remaining) {
        fprintf(stderr, "unused replay coordinates\n");
        _Exit(2);
    }
}

static void replay_bytes(void *out, size_t size)
{
    if (!remaining) {
        remaining = getenv("A4_REPLAY_COINS");
        atexit(check_consumed);
    }
    if (!remaining || !*remaining || size != sizeof(uint64_t)) {
        fprintf(stderr, "insufficient replay coordinates or unsupported limb width\n");
        _Exit(2);
    }
    char *end;
    errno = 0;
    uint64_t value = strtoull(remaining, &end, 10);
    if (errno || end == remaining || (*end && *end != ',')) {
        fprintf(stderr, "invalid replay coordinate\n");
        _Exit(2);
    }
    remaining = *end ? end + 1 : end;
    memcpy(out, &value, sizeof(value));
}

#define arc4random_buf replay_bytes
#include "../../a4.c"

#ifndef A4_HAVE_ARC4
#error "This diagnostic targets the arc4random_buf build used in the review."
#endif
