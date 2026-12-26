# Rain and rising air from the column's budgets

- Proposal #: 0010
- Start Date: 2026-12-21
- Status: implemented (stages 1, 2 and 4, 22 December 2026; stage 3 tried and rejected)
- Origin: review of the climate layer after monsoon rounds 1 and 2

## Summary

Replace the climate layer's prescribed rising and sinking air (latitude bands corrected by
separate factors) with rising air worked out from each column's energy and water budgets, in
stages, each judged against a stricter scoreboard and kept only if it wins.

## Motivation

Measured on Earth's topography, land between 65°S and 65°N, RMSE of log10 annual rain against
GPCP, with the pattern correlation in brackets:

| | all | 0–12° | 12–35° | 35–65° |
|---|---|---|---|---|
| Observed mean rain of each latitude, nothing else | 0.37 (0.61) | 0.21 (0.40) | 0.50 (0.46) | 0.25 (0.31) |
| Before the monsoon rounds | 0.57 (0.51) | 0.43 (0.16) | 0.78 (0.37) | 0.28 (0.57) |
| Now | 0.43 (0.65) | 0.32 (0.16) | 0.58 (0.58) | 0.26 (0.58) |
| Now, given the observed winds and sea temperatures | 0.44 (0.74) | 0.34 (0.33) | 0.50 (0.76) | 0.41 (0.51) |

- **The rain model is the limit, not the winds.** Observed winds improve the pattern but not
  the error.
- **Near the equator the model hardly places rain at all** (correlation 0.16).
- **Contrasts are too strong**: the spread of log10 land rain is 0.73, observed 0.51.
- **Two solstice seasons are not the main fault.** GPCP's own DJF and JJA mean is within 0.07
  of its annual rain (0.10 within 12° of the equator). At Nairobi that mean is 664 mm; the
  model gives about 3500 on the 1024-wide map.
- **The correction factors trade errors.** Dropping the subtropical highs, the sea-temperature
  factor and the wind-divergence term lowers the error from 0.43 to 0.39 but takes Delhi from
  429 to 7 mm and raises steppe on six generated worlds from 14.5 to 16.8%.
- **Water is not conserved.** Transport loses 54–127 mm/yr of the globe's rain (6–15%), the
  divergence term returns 14–62, and the rescaling to a global total hides the difference.

## Design

Stages, in order. Each is specified, tested and measured before the next starts.

1. **Scoreboard.** Rain by latitude band and by season, land and sea, as error and pattern
   correlation, beside the latitude-only baseline; on the model's winds and on observed ones;
   generated worlds' desert and steppe shares. It replaces station totals as the target.
2. **Closed water budget.** Vapour carried in flux form, so what leaves one cell enters the
   next and convergence needs no separate factor, weight or clamp; no hidden loss for the
   global rescaling to cover.
3. **Rising air from the energy budget.** A column that gains energy (sunlight, surface heat,
   the greenhouse) rises, one that loses it sinks, and the tropospheric temperature evens out
   between them by gravity waves (one baroclinic mode, after Neelin & Zeng 2000). It replaces
   the rain bands, the rain lag, the monsoon descent, the highs and the sea-temperature factor
   within the tropics; mid-latitude storm tracks keep today's treatment at first.
4. **More of the year**, if the scoreboard still asks for it.

Painted or edited winds stay an input: rain then follows them, through stage 2's transport.

### Evidence for stage 3

A throwaway prototype at 2° with observed sea temperatures and a land bucket:

- 0–12° land pattern correlation 0.54, against 0.16 now (0.33 now on observed inputs, the
  fairer comparison); error 0.38 against 0.32.
- Overall far worse than today: 0.83 (0.36). It makes false deserts, puts rain in Arabia and
  Australia, and has no useful mid-latitude rain (correlation 0.01).
- Land is sensitive: small changes to the energy terms tip regions between wet and dry.
- It takes about 100 s for two model years on one core, too slow as it stands.

It places tropical rain better and is not close to a replacement.

### Results (22 December 2026)

- **Stage 1**: `scripts/real-earth/rain_score.py`.
- **Stage 2**: `geoforge-rain`. Land error 0.43 → 0.31 on own winds and 0.44 → 0.25 on observed
  ones; the table and the held-out scores are in `docs/V2_REALISM.md`.
- **Stage 3**: rejected. The energy-budget circulation, alone and coupled to the water budget,
  scored 0.60 where it was fitted and 0.77 on regions held back, against 0.67 for the model it
  was to replace, and the fit kept turning it down to nothing. By the rule under Open
  Questions, stage 2 stands.
- **Stage 4**: the budget already steps through the whole year between the two solstices.

## Alternatives Considered

- **More tuning rounds.** Cheap, and they do lower the error, but the factors trade regions
  against each other and are fitted to Earth.
- **Add spring and autumn now.** At most about a tenth of a log unit near the equator, and it
  does not fix East Africa.
- **Delete the weak factors.** Lower average error, no Indian monsoon.

## Open Questions

- Whether stage 3 can be made robust for bodies unlike Earth, and fast enough.
- When to stop: if stage 3 does not beat the stage 2 model over land in every band, on its own
  winds, keep stage 2 and record the result.
- The Earth A/B page's targets if the scoreboard changes.
