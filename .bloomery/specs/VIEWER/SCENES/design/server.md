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
