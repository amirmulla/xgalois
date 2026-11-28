# Contributing to XGalois

Thanks for your interest in improving XGalois! This document explains how to
build, test, and submit changes.

## Ground rules

- **Correctness first.** Every new algorithm needs unit tests, and wherever
  SageMath has an equivalent, a golden vector or live-oracle check
  (`test/oracle/`).
- **Header-only C++20.** Library code lives under `xgalois/` and must compile
  with GCC 11+ and Clang 14+ in both Bazel and CMake builds.
- **Google C++ style.** Formatting is enforced by `clang-format` in CI
  (`.clang-format`); static checks use `.clang-tidy`.
- **No silent behaviour changes.** Public API changes must be noted in
  `CHANGELOG.md` under `[Unreleased]`.

## Development setup

```bash
git clone https://github.com/amirmulla/xgalois.git
cd xgalois

# CMake
cmake -S . -B build -DCMAKE_BUILD_TYPE=Debug -DCMAKE_CXX_STANDARD=20
cmake --build build --parallel 2
ctest --test-dir build --output-on-failure

# Bazel (Bzlmod)
bazel test //test:galois_field_tests --test_output=errors
bazel test --config=asan  //test:galois_field_tests
bazel test --config=ubsan //test:galois_field_tests
bazel test --config=tsan  //test:galois_field_tests
```

Python bindings:

```bash
pip install -e .[dev]
pytest python/tests
```

SageMath oracle (optional, requires SageMath 10.5 or the
`sagemath/sagemath:10.5` Docker image) — see the README section
*SageMath 10.5 Live Differential Oracle*.

## Adding a new test

1. Create `test/<module>/<name>_test.cpp` using GoogleTest.
2. Register it in **both** build systems:
   - `test/CMakeLists.txt`: `xgalois_add_test(<name>_test <module>/<name>_test.cpp)`
   - `test/BUILD.bazel`: a `cc_test` target **and** an entry in the
     `galois_field_tests` suite.

## Adding a new code family

Derive from `xg::coding::AbstractLinearCode<Field>` (or `AbstractCode<Field>`
for non-linear codes) and register encoders/decoders by name:

```cpp
this->RegisterEncoder("MyEncoder", [](const AbstractCode<Field>& c) {
  return std::make_shared<MyEncoder<Field>>(c);
});
this->RegisterDecoder("MyDecoder", [](const AbstractCode<Field>& c) {
  return std::make_shared<MyDecoder<Field>>(c);
});
```

`test/coding/coding_framework_test.cpp` contains a complete, minimal example
(`RepetitionCode`).

## Commit and PR conventions

- Use [Conventional Commits](https://www.conventionalcommits.org/):
  `feat(coding): ...`, `fix(field): ...`, `perf(simd): ...`, `docs: ...`,
  `ci: ...`, `test: ...`, `refactor: ...`.
- Keep PRs focused; include benchmark numbers for `perf` changes
  (`benchmark/suite`).
- All CI jobs (Bazel GCC/Clang, CMake GCC/Clang + install, sanitizers,
  clang-format, docs, SageMath oracle) must pass.

## Releasing (maintainers)

1. Move `[Unreleased]` entries in `CHANGELOG.md` into a new version section.
2. Bump versions in `CMakeLists.txt`, `MODULE.bazel`, `pyproject.toml`,
   `python/xgalois/__init__.py`, and `README.md`.
3. Merge to `main`, then push an annotated tag `vX.Y.Z`. The `Release`
   workflow verifies `FetchContent` against the tag and publishes the GitHub
   Release using the matching `CHANGELOG.md` section.

## License

By contributing you agree that your contributions are licensed under the
[MIT License](LICENSE).
