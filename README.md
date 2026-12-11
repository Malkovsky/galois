# Galois

Practical library for some common algorithms over $\mathbb{F}_{2^8}$.

## Lin-Chung-Han variant of Reed-Solomon codes

**UPD**. [catid/cheetah](https://github.com/catid/cheetah) *is most likely the fastest library on RS codes for erasure channel*.

The [Lin-Chung-Han (LCH) transform](https://arxiv.org/abs/1404.3458) is an
additive FFT-like transform over fields $\mathbb{F}_{2^m}$. For an $RS(n, k)$
code, it enables practical encoding and erasure decoding in
$\mathcal{O}(n\log\min(k, n-k))$ time. A canonical implementation is
[Leopard-RS](https://github.com/catid/leopard). This library provides:

- [XDRS](https://github.com/fastecc/xdrs)-derived low- and high-rate LCH decoders.
- Arbitrary positive data/recovery dimensions whose normalized power-of-two
  mother code fits 256 symbols.
- Fine-tuned AVX2 and [GFNI](https://builders.intel.com/docs/networkbuilders/galois-field-new-instructions-gfni-technology-guide-1-1639042826.pdf) kernels.

High-rate codewords use Leopard-compatible encoding.

### Benchmarks

Performance comparison of $RS(256, k)$ implementations:

![RS backend comparison](docs/images/rs_backend_comparison.svg)

[Open the benchmark report on GitHub Pages](https://malkovsky.github.io/galois/).

### Reed-Solomon product codes

Our paper,
[Anchored Iterative Decoding of Reed-Solomon Product Codes for High-Rate Magnetic Tape Storage](https://arxiv.org/abs/2611.09366)
(Alexander Chvanov and Nikolay Malkovsky, 2026), uses the decoder implemented
in this repository for $RS(256,224)\times RS(175,173)$. The decoder uses anchor
decoding and binary image analysis to address miscorrections and stall patterns.

The LCH component decoder uses a $\mathcal{O}((n-k)^2)$ variant of the modular
approach by [Tang and Han](https://arxiv.org/pdf/2207.11079).
See [Product code sampling experiments](manuals/rs-product-test.md) for build and
run instructions.

## Build

```bash
cmake --preset release
cmake --build --preset release
ctest --preset release
```

## Manuals

[Product code sampling experiments](manuals/rs-product-test.md)
