# Security Policy

## Supported versions

| Version | Supported |
| ------- | --------- |
| 1.0.x   | ✅        |
| < 1.0   | ❌        |

## Reporting a vulnerability

Please **do not** open a public issue for security problems.

Report vulnerabilities privately through GitHub's
[private vulnerability reporting](https://github.com/amirmulla/xgalois/security/advisories/new).
Include:

- affected version / commit,
- a minimal reproducer (input, field parameters, code),
- the impact you observed (crash, memory corruption, incorrect result,
  timing leak, ...).

You should receive an acknowledgement within 7 days. We aim to ship a fix or
mitigation within 90 days and will credit reporters unless they prefer to
remain anonymous.

## Scope and caveats

XGalois is a research and engineering library for computational algebra and
coding theory. Unless a component is **explicitly documented as
constant-time** (for example the Canright `CompositeGF256Tower`, `GF128`
GHASH multiplication, and the elliptic-curve Montgomery ladder), you must
assume its running time and memory access pattern depend on secret data.
Do not use other components to process secret key material without your own
side-channel review.

In scope:

- memory-safety bugs (out-of-bounds, use-after-free, UB) reachable through the
  public API, including parsers and database loaders;
- incorrect results in documented constant-time routines or timing leaks in
  them;
- denial of service via crafted inputs (unbounded allocation, infinite loops).
