# A4, version 2: anchored primality test on the scalar Montgomery kernel of the reference SQFT3
GMP_PREFIX ?= /opt/homebrew/opt/gmp
CPPFLAGS += -isystem $(GMP_PREFIX)/include
CFLAGS += -O3 -std=c11 -Wall -Wextra -Wno-unused-function
LDLIBS += -L$(GMP_PREFIX)/lib -lgmp -lm
KERNEL = ../../../grhprime/notes/frobenius/sqft3_fast.c

target/a4v2: a4v2.c primes_gap.h $(KERNEL)
	mkdir -p target
	$(CC) $(CPPFLAGS) $(CFLAGS) a4v2.c $(LDLIBS) -o $@

# the table of prime gaps is checked in; this rule only documents how it was made
primes_gap.h:
	python3 gen_primes.py

# self test of the binary, then the exact acceptance counts on small moduli (minutes)
check: target/a4v2
	target/a4v2 selftest
	FULL=700 PER=80 python3 ref/check_counts.py 9 4000 12 24

# the 848 primes of ../data in ten option sets (and, when that study is present, the plans
# against the build this version was derived from: odd-order/comparison/fable-a4/early-components);
# then the certified corpus, the constructed composites and the validation panel
check-primes: target/a4v2
	python3 ref/primes_check.py
	python3 ref/composites_check.py

# sanitizer build for the tests above (slow)
target/a4v2-san: a4v2.c primes_gap.h $(KERNEL)
	mkdir -p target
	$(CC) $(CPPFLAGS) -O1 -g -std=c11 -fsanitize=address,undefined -fno-omit-frame-pointer a4v2.c $(LDLIBS) -o $@

clean:
	$(RM) target/a4v2 target/a4v2-san
.PHONY: check check-primes clean
