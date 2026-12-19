# CircMDS research report

Generated UTC: 2026-12-18T08:01:04.429321+00:00

Project: Access-2026-59258

Researcher: 

Mode: full

## Exact algebra and verification

```json

{
  "total": 8795,
  "certified": 8795,
  "c2_equal": 8794,
  "trinomials": 31,
  "reference_mismatched_fields": 0
}


{
  "all": {
    "checked": 5699185,
    "mds": 3534140,
    "violations": 0,
    "tight_k0": 264,
    "tight_k1": 320,
    "tight_k2": 172,
    "minimizers": 268
  },
  "degree8": {
    "checked": 6184,
    "mds": 2540,
    "violations": 0,
    "tight_k0": 112,
    "tight_k1": 112,
    "tight_k2": 92,
    "minimizers": 92
  },
  "criterion_pairs": 1966080,
  "criterion_disagreements": 0,
  "criterion_mds_pairs_per_basis": [
    62496
  ]
}

```

| n | bases | Sigma_min_low | Sigma_min_high | Xd_min_low | Xd_min_high | c2_equal | certified | trinomials |
|---|---|---|---|---|---|---|---|---|
| 4 | 3 | 3 | 8 | 60 | 80 | 2 | 3 | 2 |
| 5 | 6 | 3 | 8 | 72 | 92 | 6 | 6 | 2 |
| 6 | 9 | 3 | 9 | 84 | 108 | 9 | 9 | 3 |
| 7 | 18 | 3 | 12 | 96 | 132 | 18 | 18 | 4 |
| 8 | 30 | 8 | 14 | 128 | 152 | 30 | 30 | 0 |
| 9 | 56 | 3 | 16 | 120 | 172 | 56 | 56 | 4 |
| 10 | 99 | 3 | 18 | 132 | 192 | 99 | 99 | 2 |
| 11 | 186 | 3 | 21 | 144 | 216 | 186 | 186 | 2 |
| 12 | 335 | 3 | 22 | 156 | 232 | 335 | 335 | 4 |
| 13 | 630 | 8 | 27 | 188 | 264 | 630 | 630 | 0 |
| 14 | 1161 | 3 | 27 | 180 | 276 | 1161 | 1161 | 2 |
| 15 | 2182 | 3 | 33 | 192 | 312 | 2182 | 2182 | 6 |
| 16 | 4080 | 9 | 33 | 228 | 324 | 4080 | 4080 | 0 |

## Selected circuits (heuristic upper bounds)

| matrix | f | direct_xor | paar_det | paar_restart_best | distance_guided_best | best_verified_xor | best_verified_depth | roundtrips_passed |
|---|---|---|---|---|---|---|---|---|
| AES | 0x11b | 152 | 108 | 108 | 108 | 108 | 3 | 10000 |
| YM-C4 | 0x14d | 148 | 101 | 100 | 100 | 100 | 4 | 10000 |
| YM-C4d | 0x187 | 128 | 116 | 116 | 116 | 116 | 3 | 10000 |
| LS16 | 0x1c3 | 128 | 116 | 116 | 116 | 116 | 3 | 10000 |
| YM-C4s | 0x1c3 | 156 | 102 | 98 | 98 | 98 | 4 | 10000 |
| HAD-I | 0x165 | 160 | 103 | 101 | 102 | 101 | 5 | 10000 |

## Related differentials

| matrix | f | pairs | triples |
|---|---|---|---|
| AES | 0x11b | 9180 | 3060 |
| YM-C4 | 0x14d | 6120 | 2040 |
| YM-C4d | 0x187 | 6120 | 2040 |
| LS16 | 0x1c3 | 6120 | 2040 |
| YM-C4s | 0x1c3 | 9180 | 3060 |
| HAD-I | 0x165 | 3060 | 1020 |

## Experimental environment

OS: Windows-11-10.0.26100-SP0

CPU: Intel64 Family 6 Model 189 Stepping 1, GenuineIntel

Compiler: g++.exe (MinGW-W64 x86_64-ucrt-posix-seh, built by Brecht Sanders, r3) 14.2.0
Copyright (C) 2024 Free Software Foundation, Inc.
This is free software; see the source for copying conditions.  There is NO
warranty; not even for MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.

Flags: ['-O3', '-std=c++17']

Python: 3.12.10 (tags/v3.12.10:0cc8128, Apr  8 2025, 12:21:36) [MSC v.1943 64 bit (AMD64)]

NumPy: 2.3.5

Actual command and configuration: see environment.json and config_used.json. For the Python optimizers report Python/NumPy, not the C++ compiler.

## Method limitations

The distance-guided method is a different, explicitly labelled heuristic, not the original Boyar–Peralta implementation. Xiang outputs are not fabricated; import real external SLPs with source information and verify them, or omit claims about running that optimizer. New timings concern this run only. Truncated activity bounds are not a complete-cipher security proof.