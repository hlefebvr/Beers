// Layout-perturbation pad: a build-time knob (cmake -DBEERS_PAD=N) that inserts
// N bytes into libbeers' .text and .data segments without changing any
// behavior.  Used to detect / reproduce binary-layout nondeterminism: solver
// trajectories must be invariant under BEERS_PAD.  See branch layout-determinism.
#ifndef BEERS_PAD
#define BEERS_PAD 0
#endif

#if BEERS_PAD > 0

#define BEERS_STR2(x) #x
#define BEERS_STR(x) BEERS_STR2(x)

extern "C" {
// .data pad (initialized so it occupies the data segment, shifting every
// subsequent global by BEERS_PAD bytes).
volatile char beers_layout_pad_data[BEERS_PAD] = {1};
// .bss pad.
volatile char beers_layout_pad_bss[BEERS_PAD];

// .text pad: a never-called function whose body is BEERS_PAD bytes of filler,
// shifting the addresses of subsequently linked functions.
__attribute__((noinline, used)) void beers_layout_pad_text() {
  asm volatile(".skip " BEERS_STR(BEERS_PAD) ", 0x90");
}

// Keep everything alive.
volatile void* beers_layout_pad_anchor[] = {
    (void*)beers_layout_pad_data, (void*)beers_layout_pad_bss,
    (void*)&beers_layout_pad_text};
}

#endif
