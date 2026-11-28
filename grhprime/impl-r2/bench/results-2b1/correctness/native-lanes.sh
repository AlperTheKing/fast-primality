#!/bin/sh
set -eu
cd "$(dirname "$0")/../../.."
rg -n 'if matches!\(cfg.method, Method::Gmp24|return Ok\(match v|__gmpz_probab_prime_p\(|fmpz_is_probabprime\(' src/lib.rs src/integer.rs native.c
pkg-config --modversion flint gmp
python3 -B - <<'PY'
import ctypes, ctypes.util
f=ctypes.CDLL(ctypes.util.find_library('flint'))
assert f.flint_get_num_threads()==1
print('Installed FLINT default thread count: 1')
PY
if nm -u target/release/examples/decision_campaign | rg -i 'flint_set_num_threads|flint_set_num_workers|flint_request_threads'; then exit 1; fi
echo 'No FLINT threading configuration or worker requests imported by the decision example.'
if nm -u "$(pkg-config --variable=libdir gmp)/libgmp.dylib" | rg -i 'pthread_create|dispatch_(async|apply|group)|thrd_create'; then exit 1; fi
echo 'No system thread creation or parallel-dispatch imports in the linked GMP library.'
