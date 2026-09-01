// Layout-perturbation pad: a build-time knob (cmake -DHBS_PAD=N) that inserts
// N bytes into libhighs' .text and .data segments without changing any
// behavior.  Used to detect / reproduce binary-layout nondeterminism: solver
// trajectories must be invariant under HBS_PAD.  See branch layout-determinism.
#ifndef HBS_PAD
#define HBS_PAD 0
#endif

#if HBS_PAD > 0

#define HBS_STR2(x) #x
#define HBS_STR(x) HBS_STR2(x)

extern "C" {
// .data pad (initialized so it occupies the data segment, shifting every
// subsequent global by HBS_PAD bytes).
volatile char hbs_layout_pad_data[HBS_PAD] = {1};
// .bss pad.
volatile char hbs_layout_pad_bss[HBS_PAD];

// .text pad: a never-called function whose body is HBS_PAD bytes of filler,
// shifting the addresses of subsequently linked functions.
__attribute__((noinline, used)) void hbs_layout_pad_text() {
  asm volatile(".skip " HBS_STR(HBS_PAD) ", 0x90");
}

// Keep everything alive.
volatile void* hbs_layout_pad_anchor[] = {
    (void*)hbs_layout_pad_data, (void*)hbs_layout_pad_bss,
    (void*)&hbs_layout_pad_text};
}

#endif
