#!/bin/bash
# usage: run_gmalloc.sh [-b] BINARY ARGS... (stdin passed through)
# Guard Malloc: every heap block ends on the last bytes of a page that is followed by an
# unmapped page (-b: starts at the beginning of a page that follows one).  A limb read or
# written past a block faults in whatever code does it, libgmp's assembly included.
if [ "$1" = "-b" ]; then export MALLOC_PROTECT_BEFORE=1; shift; fi
export DYLD_INSERT_LIBRARIES=/usr/lib/libgmalloc.dylib
export MALLOC_POINTER_SIZE=1 MALLOC_FILL_SPACE=1
exec "$@"
