# makefile for gcc

# Uncomment the following if you need a specific compiler.
#CC=gcc

CFLAGS:=-O2 -Wall
LDFLAGS:=-s
LIBS:=-lm

all: model lmodel corr loudnessgate_harness

corr: corr.c
	$(CC) $(CFLAGS) $(LDFLAGS) -o $@ $< $(LIBS)

model: model.c
	$(CC) $(CFLAGS) $(LDFLAGS) -o $@ $< $(LIBS)

lmodel: model.c
	$(CC) $(CFLAGS) -DLSAMPL $(LDFLAGS) -o $@ $< $(LIBS)

loudnessgate_harness: loudnessgate_harness.c
	$(CC) $(CFLAGS) -o $@ $< -lsox $(LIBS)

clean:
	rm -f model lmodel corr loudnessgate_harness *~ A B
