# Scanner `.dat` water-reference audit

Inventory source: `scanner_dat_inventory()` in [`mrs_megapress_lcmodel/inventory.py`](../mrs_megapress_lcmodel/inventory.py).

## Pairing rules

Water-reference candidates match filenames containing `ws_off`, `vapor_off`, `svs_se`, `press_ws_off`, or **`AdjFre`**.

For **series-flat** layouts (E14), each edit `.dat` is paired with the **immediately preceding** `AdjFre` file in the sorted RAW directory listing.

For **per-sample** layouts (E1, E6, E11), water refs are taken from the sample's `RAW/<SAMPLE>/` folder when present.

## Status by series (after audit)

| Series | Layout | Water refs | Notes |
| --- | --- | --- | --- |
| E1-E4 | per_sample | Paired | `vapor_off` / `svs_se` refs present |
| E6 | per_sample | Paired | `vapor_off` refs present |
| E7 | per_sample | Mostly paired | Some samples lack refs -> SVD fallback |
| E8, E9 | per_sample | Mixed | Check inventory CSV for gaps |
| E11 | per_sample | **Missing** | Only edit `.dat` in `RAW/GELxx/`; use `dat-water-svd-hybrid` |
| E14 | series_flat | **Paired (11/11)** | AdjFre files paired with edit `.dat` |

Regenerate inventory:

```sh
make prepare-scanner-dat RUN_ID=audit
# inspect runs/audit/scanner-dat/scanner_dat_inventory.csv
```

When no water reference exists, coil combination falls back to SVD (`coil_combine_fallback=true` in `meta.json`). The `dat-water-svd-hybrid` profile uses water weights when available and edit-OFF-aware SVD otherwise.
