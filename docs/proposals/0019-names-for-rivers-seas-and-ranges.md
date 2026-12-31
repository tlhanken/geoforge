# Names for rivers, seas and ranges

- Proposal #: 0019
- Start Date: 2026-12-31
- Status: implemented (31 December 2026)
- Origin: the first item of `docs/TODO.md`

![Seed 42 with its continents, seas, ranges and great rivers named by the peoples beside them, a trial](../images/0019-names-trial.png)

## Summary

Oceans, seas, continents, islands, mountain ranges, lakes and great rivers get names, each given by the people who
live beside it in the sound of their own language. Nothing else in a world changes.

## Motivation

Peoples, towns, states and faiths have names, but the land does not. A town "at a river mouth" cannot say which river,
and a map has nothing to call the sea its harbours trade across.

## Design

1. **Seas and continents** are water and land split at their narrows: a sea is its own where the way out is
   narrower than 0.8 of its greatest breadth, a continent where the neck is narrower than 0.2. Water of 14 million km²
   and more is an ocean; land of 3 million is a continent, and less is an island.
2. **Ranges** are ground whose relief within 20 km is over 400 m, split the same way at 0.7.
3. **Rivers** are followed up from the mouth by the greater branch, and each branch left is a river of its own. Those of
   300 m³/s and 200 km get a name, one from spring to mouth. Lakes of 1,000 km² do too.
4. **Who names it**: the people with the most of its own living along it, within 100 km for seas and ranges. What
   nobody lives by gets the plain namer's name.
5. **How it sounds**: a word in that people's language, with the plain kind added: Pudas Sea, Kearden Mountains. Naming
   styles get no parts for seas and ranges: a culture keeps its style with it, so every world's peoples would be out of date.
6. **Product.** `features`, a list in a layer of its own after `states`: kind, name, who gave it, size, where its label
   goes, and its cells or course. Names and kinds are edited like those of towns; a name set by hand stays.
7. **Shown** as labels in the viewer that thin out from afar, in the place box, in what is told at a place, in the
   report and on local maps' rivers. Towns are made before names are, and do not say which river they stand by.

## Measured in a trial

The rules above were set on Earth's own map at half a degree, looking at places whose names everybody knows. They have
not been tried on another map of Earth. The numbers are the trial's; those of the layer are in the `earth_features` known case.

| Earth | On their own | Taken together |
|---|---|---|
| 31 points in seas and oceans | 19, among them the Mediterranean, Black, Red, Baltic, North, Caribbean, Hudson Bay and Persian Gulf | the Arabian Sea and Bay of Bengal with the Indian Ocean; Okhotsk, Bering, East China, Celebes and Philippine seas in one; Labrador Sea with the North Atlantic; North and South Pacific |
| 15 lands and islands | 11, among them Africa, both Americas and Australia | Europe, Asia, India and Arabia are one |
| 30 points in ranges | 22, among them the Alps, Urals, Atlas, Scandes and Appalachians | Himalaya with Karakoram, Tian Shan and Kunlun; Caucasus with Zagros; Rockies with the Sierra Nevada. The Andes come out as three |

Seed 42 gets 35 seas and oceans, 41 lands and islands, 71 ranges and 503 rivers (lakes were not tried). Five islands and
one river have nobody by them. The trial took 10 seconds in Python.

## Alternatives Considered

- **Every coast's own name for a sea**, as the Channel is also la Manche. True to life, but a map needs one. The other
  names can be added later.
- **Seas by depth.** Shelves run along coasts and do not close seas off.
- **Translated names**, such as Black Sea or Long River. They would need words with meanings, which the styles lack.
- **Ranges from the plates' edges.** Old ranges have none.

## Open Questions

- Great rivers often have one name per country. One name each to begin with.
- Regions within a continent (deserts, plains, forests), and gulfs open to an ocean like Bengal's. Left out for now.
