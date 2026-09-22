# Changelog for DarkHistory Experiments
This file tracks all modifications and experiments made to DarkHistory in SV's branch.  
Entries are listed in reverse chronological order (most recent first).

---

## [2025-10-15] - Sonali
- [Removed] exp(-time_func(rs)/lifetime) factor in inj_rate_ds in physics_sv.py.
```python
elif inj_type == 'decay_ds': 
    #SV commented the exp to reproduce DM case for DH with constant factor suppression for short lifetime [15.10.25]
    return fDS*rho_DM*rs**3/lifetime
```


## [2025-10-02] - Sonali
- [Fixed] Added zero-division protection for `norm_fac` in lowE_electrons.py,lowE_photons.py, lowE_deposition.py:
This prevents errors when `dE_dVdt_inj` is zero.
```python
if dE_dVdt_inj == 0:
    norm_factor = 0
else:
    norm_factor = phys.nB * rs**3 / (dt * dE_dVdt_inj)
```

