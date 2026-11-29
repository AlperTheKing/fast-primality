#!/bin/sh
# Build the two harnesses (optimised as the program itself, and with the sanitizers).
# Writes only inside this directory.
set -e
cd "$(dirname "$0")"
GMP=${GMP_PREFIX:-/opt/homebrew/opt/gmp}
python3 make_copies.py
mkdir -p bin
INC="-isystem $GMP/include -iquote ../.."
LIB="-L$GMP/lib -lgmp -lm"
cc $INC -O3 -std=c11 -Wall -Wextra -Wno-unused-function harness_fn.c $LIB -o bin/harness_fn
cc $INC -O3 -std=c11 -Wall -Wextra -Wno-unused-function harness_hook.c $LIB -o bin/harness_hook
cc $INC -O1 -g -std=c11 -fsanitize=address,undefined -fno-omit-frame-pointer -Wno-unused-function harness_fn.c $LIB -o bin/harness_fn_san
cc $INC -O1 -g -std=c11 -fsanitize=address,undefined -fno-omit-frame-pointer -Wno-unused-function harness_hook.c $LIB -o bin/harness_hook_san
ls -l bin
