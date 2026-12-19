# Programs of Section 4 (isomorphism classes) of the paper.  Usage: make -C iso
NAUTY = ../third_party/nauty
NSRC  = $(NAUTY)/nauty.c $(NAUTY)/nautil.c $(NAUTY)/naugraph.c $(NAUTY)/schreier.c $(NAUTY)/naurng.c $(NAUTY)/nautinv.c
CFLAGS = -O3 -march=native -DMAXN=WORDSIZE -DWORDSIZE=64 -I$(NAUTY)
PROGS = pmiso pmsemi pmpartial ddcmp dpd dpd18
all: $(PROGS)
%: %.c
	$(CC) $(CFLAGS) -o $@ $< $(NSRC)
clean:
	rm -f $(PROGS)
