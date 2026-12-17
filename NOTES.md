# Notes

Trial division to 1000, deterministic Miller-Rabin for <2^64, Brent Pollard rho with fixed seeds and a factor cache; sigma from prime-power series. Verified against brute force below 500, Carmichael/strong-pseudoprime cases, and a hard semiprime near 2^31 (about 0.04s locally). Kit contract: main.py reads /input/<id>.in, writes /output/<id>.out, 1.4s per test.
