# Documented Failure Modes and Quality-Control Guidelines (LGE)

This document summarizes the failure modes identified across 10,603 landslides (Wenchuan, Gongga, Mentougou) and the automated safeguards built into `LGEV2`.

## 1. Two-Tier `LGE/MBR` Quality-Control Screening
Validated against 167 visually verified landslides (67 Wenchuan pure-auto + 50 Gongga + 50 Mentougou):

| `LGE / MBR` major-axis ratio | Quality Flag | Recommended Action |
| :--- | :--- | :--- |
| `< 0.80` | `severe_anomaly` | Automatic extraction likely collapsed or bypassed the main axis; inspect visually or supply manual endpoints. |
| `0.80 – 0.90` | `marginal_review` | Moderate risk of local flank offset or distal truncation; recommended for optional visual QA on critical subsets. |
| `>= 0.90` | `high_confidence` | High-confidence automated reconstruction (96.2% overall recall; 100.0% on Gongga + Mentougou; 3.88% length MAPE on Wenchuan). |

## 2. Specific Failure Modes and Mitigations

1. **Coarse-DEM grid quantization (`L / DEM_grid <= 8–10`)**:
   - *Symptom*: Automatic crown/toe endpoints collapse onto adjacent DEM cells on very small landslides, producing short or transverse main lines (`LGE/MBR < 0.80`).
   - *Mitigation*: Use higher-resolution DEMs where available, or screen with `LGE/MBR < 0.80` and override endpoints manually.
2. **Lateral-flank DEM extrema**:
   - *Symptom*: Steep adjacent valley walls place the highest boundary pixel on a side flank rather than the true crown (e.g., Dashanshu).
   - *Mitigation*: Supply manual start/end points via `read_manual_endpoints()` (`--mode manual`).
3. **Branched or river-dammed distal lobes**:
   - *Symptom*: Lowest boundary pixel lies on a secondary lateral lobe instead of the primary distal toe (e.g., Donghekou).
   - *Mitigation*: Specify manual distal endpoint.
4. **Simple 3–4 vertex polygons after simplification**:
   - *Symptom*: Iterative branch pruning empties the triangle set (`0.00%` Wenchuan, `0.78%` Gongga, `3.52%` Mentougou).
   - *Mitigation*: Handled automatically via `variant = direct_endpoint_fallback` (direct segment connecting start and end points).
5. **Concave-boundary chord overshoot & oblique width transects**:
   - *Mitigation*: Handled automatically by the `boundary_polygon` containment guard in `create_main_line()` (falls back to the shared-edge midpoint chain whenever smoothed chords exceed `max_outside_m = 0.5 m` outside the polygon) and the `upstream_fraction = 0.5` filter in `get_source_width()`.
