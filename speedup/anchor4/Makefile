# A4: anchored primality test on the scalar Montgomery kernel of the reference SQFT3
GMP_PREFIX ?= /opt/homebrew/opt/gmp
CPPFLAGS += -isystem $(GMP_PREFIX)/include
CFLAGS += -O3 -std=c11 -Wall -Wextra -Wno-unused-function
LDLIBS += -L$(GMP_PREFIX)/lib -lgmp -lm
KERNEL = ../../grhprime/notes/frobenius/sqft3_fast.c

target/a4: a4.c $(KERNEL)
	mkdir -p target
	$(CC) $(CPPFLAGS) $(CFLAGS) a4.c $(LDLIBS) -o $@

# counting lemmas by exhaustive enumeration (a few minutes) and the self-test of the binary
check: target/a4
	target/a4 selftest
	cd ref && python3 check_scalar_all.py 1500
	cd ref && python3 check_ring_all.py 91 221 247 259 325 427 533 931 1183 1387 1891
	cd ref && python3 check_two_sided.py 91 221 247 259 427 533 931 1183 1387 1891
	cd ref && python3 check_negative_coset.py 91 221 247 259 325 427 533 931 1183 1387 1891
	cd ref && python3 check_negative_coset2.py 91 247 259 427 931 1183 1387 1891 231 399 651
	cd ref && python3 check_df36.py 100000

# the 127 certified vectors in seven option sets (several minutes: 16384-bit inputs)
check-corpus: target/a4
	python3 ref/corpus_check.py

# timing panels on the random primes of data/ (the machine should be idle)
panels: target/a4
	mkdir -p results
	for b in 512 1024 2048 4096 8192; do \
	  target/a4 --seeded bench data/random_$$b.txt 3 > results/random_$${b}_k128.txt; \
	  target/a4 --seeded -k 256 bench data/random_$$b.txt 3 > results/random_$${b}_k256.txt; \
	done
	python3 data/summarize.py results/random_*_k128.txt results/random_*_k256.txt

clean:
	$(RM) target/a4
.PHONY: check check-corpus panels clean
