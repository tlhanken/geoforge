# A past for states

- Proposal #: 0020
- Start Date: 2026-12-31
- Status: deferred (Trevor, 31 December 2026)
- Origin: `docs/TODO.md` (wars and falls over time), and the alternatives of proposal 0018

![Four dates of a trial on seed 42: one empire holds the west, is swallowed by a sea kingdom, and rises again](../images/0020-states-past-trial.png)

## Summary

Each state gets a past of some 600 years: when it was founded, what it won and lost, and who ruled there before. The
past is worked backwards from today's map, so today's map does not change. A full simulation, in which states fight
their way forward to a map nobody chose, is left for later, and may not be worth its cost.

## Motivation

States have a name, a colour, a kind of rule and a capital, but no age and no memory. Nothing says why a border fort
stands where it does, which city was once an empire's capital, or which two neighbours have a quarrel.

## What makes it hard

1. **Only today exists.** Towns, people, roads and technology are made for the present. States that truly fight
   forward in time need all four at every date, and wars should change them in turn.
2. **Today's map would become an outcome.** States, forts, holy places, castles and names all rest on it, and would all
   move with each change to the rules.
3. **There is little to test against.** One present can be scored against 1500. A history can be scored only on its
   habits: how long states last, how large they grow, how often land changes hands.
4. **The best model leans on Earth.** [Turchin and others (2013)](https://pmc.ncbi.nlm.nih.gov/articles/PMC3799307)
   explain 65% of where great states stood in the Old World, but only 17% once war's new tools no longer start at the
   steppe's edge. Generated worlds would need their own steppes to matter as much.

## Design: the first step

1. **The luck drifts.** Today a town's reach depends on its people, the ground and its own luck. Going back, only the
   luck changes, smoothly, with a memory of about 130 years. At year 0 it is today's luck, so the map is today's.
2. **A map every 25 years** for 600 years, drawn by the rules of proposal 0018. Kept as the towns that change hands.
3. **What is told**, from the differences: founded, conquered, broke away, lost its capital. Each state gets an age and
   its greatest extent, each town its former rulers, and each border the years it has stood.
4. **What follows from it**: claims (land lost within a century or so), rivals (neighbours who traded land) and old
   capitals. Ruined castles could later stand on borders that are gone.
5. **Where it shows**: the viewer's Past list, a slider of dates over the map, the report, and a file with the world.

### What the trial shows

A script outside Geoforge, at half the grid, before borders settle onto rivers and heights:

| | Trial, Earth's towns | Trial, seed 42 | Real |
|---|---|---|---|
| Middle lifetime of states that ended | 200 years | 160 years | most often about 200 ([324 states](https://pmc.ncbi.nlm.nih.gov/articles/PMC10691336/)) |
| People in the ten greatest states | 58% | 54% | 63% in 1500 |
| People who change rulers in a century | 33% | 43% | no figure found |

It counts states of a million people and more, over 2,000 years, as the mean of three draws. The memory of 130 years was
chosen to fit the lifetimes, so the first row is a setting and not a proof. One map takes about 5 thousandths of a second.

### What it does not do

- It says **that** a state fell, not **why**. There are no battles, kings or causes.
- It uses today's towns and people throughout, which gets less true the further back it goes. All of seed 42's peopled
  land has been settled for over 1,000 years, so 600 is within reach there.
- Swings can be too sharp: in the trial one state goes from nothing to 191 million people and back to 30.

## Who owns what

- **Geoforge** owns the past up to the day play begins, and what it leaves behind: ages, claims, rivals, old capitals.
- **The game** owns everything after: wars, conquests, treaties and falling states, starting from those facts. It never
  writes back into the world.

## Alternatives Considered

- **Simulate forward now.** The truest, and it could give causes. It needs a past for towns and people first, and moves
  every map. The first step throws nothing of it away: its products, viewer and tests would serve a simulation too.
- **Simulate forward, then steer it to today's map.** Keeps the map, but the steering would be the real author.
- **Write chronicles only**, with no maps behind them. Cheap, and they would contradict the ground.
- **Leave it all to the game.** Then ruins, forts and claims would have no common reason.

## Open Questions

- Edited states: the plan is that a painted map stands as today, and its difference from the generated one is told as
  the latest change.
- Should a state whose capital falls but whose land holds together count as the same state?
- Should towns get founding dates first? They would make the older centuries truer.
