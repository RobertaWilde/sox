# makefile for gcc

# Uncomment the following if you need a specific compiler.
#CC=gcc

CFLAGS:=-O2 -Wall
LDFLAGS:=-s
LIBS:=-lm

all: model lmodel corr transientstretch_harness

corr: corr.c
	$(CC) $(CFLAGS) $(LDFLAGS) -o $@ $< $(LIBS)

model: model.c
	$(CC) $(CFLAGS) $(LDFLAGS) -o $@ $< $(LIBS)

lmodel: model.c
	$(CC) $(CFLAGS) -DLSAMPL $(LDFLAGS) -o $@ $< $(LIBS)

transientstretch_harness: transientstretch_harness.c
	$(CC) $(CFLAGS) -I../src $(LDFLAGS) -o $@ $< \
		-L../src/.libs -lsox -Wl,-rpath,$(CURDIR)/../src/.libs \
		$(LIBS) -lltdl

clean:
	rm -f model lmodel corr transientstretch_harness *~ A B
