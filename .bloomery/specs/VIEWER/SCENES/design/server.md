# Search and server

Finding things and serving them.

## Search

Names are found among the bodies made, their systems, the stars near them and the galaxies
near the home galaxy; anything else is reached by its address, with or without the universe
part. Breadcrumbs lead back up.

## Server

A local web server serves the page and an API by address; query strings are percent-decoded,
with `+` as a space.

## Connections

Each connection carries one request and is closed once it is answered, each on its own
thread, so no request waits behind a connection a browser keeps open. A request's headers
and body are read and passed over; a connection that closes before its request is whole gets
no answer.

## Maps

A made world's stored layers are loaded once and kept while their stamp (a hash of what the
world stores) stays the same. A body's maps are drawn no wider than its world, a browser
magnifying them as well as a resampler would, and kept by body, map, width and stamp; a map
asked for with its body's stamp may be kept by the browser.

## Warm start

As it starts, the server works out the home galaxy's view and nebulae, the stars around the
focus and their habitability, and the focus world's layers.

## Parallel work

Work spread over many systems reads what it needs first and takes no lock while it runs, so a
body being made, which holds the universe, never waits on it.
