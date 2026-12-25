# Commands

What `geoforge` offers.

## Surface

The commands are `new`, `focus`, `generate`, `plan`, `status`, `export`, `import`, `reset`,
`render`, `show`, `place`, `local`, `positions`, `sky`, `weather`, `almanac`, `weather-map`, `names`, `seed`,
`stats`, `compare`, `report`, `star`, `stars`, `constellation`, `universe`, `visit` and
`census`, each with its own help.

## Arguments

A new world is universe 42's default body on a 2048-cell grid unless told otherwise; `--at`
names an address, `--archetype` a real body and `--body` a body file, the last two excluding
addresses and each other. Arguments are checked by clap.

## Exit codes

A command exits 0 when it succeeds and 1 with its error when it fails; a usage error exits
2.

## Star lists

Star lists export and import as CSV, fields quoted where they hold commas or quotes.
