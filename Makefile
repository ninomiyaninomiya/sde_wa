# Simple Makefile for systems without CMake.
#   make            build libsde_wa.a
#   make check      build and run the tests
#   make install PREFIX=/usr/local

CC      ?= cc
CFLAGS  ?= -O2
AR      ?= ar
PREFIX  ?= /usr/local

# Flags the build needs.  They are kept out of CPPFLAGS and CFLAGS, which are
# left to the user, so that "make CFLAGS=..." does not drop them.
SDE_WA_CPPFLAGS = -Iinclude -Isrc
SDE_WA_CFLAGS   = -std=c99 -Wall -Wextra -pedantic

SRC  = src/sde_wa.c src/sde_wa_em.c src/sde_wa_nv.c src/sde_wa_nn.c src/sde_wa_butcher.c
OBJ  = $(SRC:.c=.o)
LIB  = libsde_wa.a
TESTS = tests/test_api tests/test_weak_order

all: $(LIB)

$(LIB): $(OBJ)
	rm -f $@
	$(AR) rcs $@ $(OBJ)

src/%.o: src/%.c include/sde_wa.h include/sde_wa_errno.h $(wildcard src/*.h)
	$(CC) $(SDE_WA_CPPFLAGS) $(CPPFLAGS) $(SDE_WA_CFLAGS) $(CFLAGS) -c $< -o $@

tests/%: tests/%.c $(LIB)
	$(CC) $(SDE_WA_CPPFLAGS) $(CPPFLAGS) $(SDE_WA_CFLAGS) $(CFLAGS) $< $(LIB) -lm -o $@

check: $(TESTS)
	@for t in $(TESTS); do ./$$t || exit 1; done

install: $(LIB)
	install -d $(DESTDIR)$(PREFIX)/lib $(DESTDIR)$(PREFIX)/include
	install -m 644 $(LIB) $(DESTDIR)$(PREFIX)/lib/
	install -m 644 include/sde_wa.h include/sde_wa_errno.h $(DESTDIR)$(PREFIX)/include/

clean:
	rm -f $(OBJ) $(LIB) $(TESTS)

.PHONY: all check install clean
