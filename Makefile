CC      = gcc
CFLAGS  = -Wall -Wextra -std=c99
LIBOBJS = roots.o integration.o interpolation.o linear.o

all: numerical tests

numerical: demo.o $(LIBOBJS)
	$(CC) $(CFLAGS) -o numerical demo.o $(LIBOBJS) -lm

tests: test_numerical.o $(LIBOBJS)
	$(CC) $(CFLAGS) -o tests test_numerical.o $(LIBOBJS) -lm

roots.o: roots.c roots.h
	$(CC) $(CFLAGS) -c roots.c

integration.o: integration.c integration.h roots.h
	$(CC) $(CFLAGS) -c integration.c

interpolation.o: interpolation.c interpolation.h
	$(CC) $(CFLAGS) -c interpolation.c

linear.o: linear.c linear.h
	$(CC) $(CFLAGS) -c linear.c

demo.o: demo.c roots.h integration.h interpolation.h linear.h
	$(CC) $(CFLAGS) -c demo.c

test_numerical.o: test_numerical.c roots.h integration.h interpolation.h linear.h
	$(CC) $(CFLAGS) -c test_numerical.c

clean:
	rm -f $(LIBOBJS) demo.o test_numerical.o numerical tests
