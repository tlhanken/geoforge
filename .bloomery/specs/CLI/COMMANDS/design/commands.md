# Commands

What `geoforge` offers.

## Surface

The commands are `new`, `clear`, `focus`, `generate`, `plan`, `status`, `export`, `import`, `reset`,
`render`, `show`, `place`, `local`, `positions`, `sky`, `weather`, `almanac`, `weather-map`, `names`, `seed`,
`stats`, `compare`, `report`, `star`, `stars`, `constellation`, `universe`, `visit` and
`census`, each with its own help.

## Arguments

A new world is universe 42's default body on a 2048-cell grid unless told otherwise; `--at`
names an address, `--archetype` a real body and `--body` a body file, the last two excluding
addresses and each other. Arguments are checked by clap.

## Quick worlds

`new --quick` makes a world for a quick look: 512 cells wide unless told otherwise, its climate on a
coarse grid. Its lands and climates are the full world's, less finely drawn;
its peoples and towns are its own.

## Starting over

`new --fresh` first clears away what the directory holds, so the world made is this build's from
scratch; `clear` only clears. Both leave a directory with the user's own work alone and say what
keeps it: `new --fresh` names the commands that build around the work or lose it, and
`clear --edits` loses it.

## Exit codes

A command exits 0 when it succeeds and 1 with its error when it fails; a usage error exits
2.

## Star lists

Star lists export and import as CSV, fields quoted where they hold commas or quotes.
