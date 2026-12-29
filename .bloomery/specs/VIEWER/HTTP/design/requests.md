# Requests

One request a connection, from the page or a program.

## Connections

Each connection carries one request and is closed once it is answered, each on its own
thread, so no request waits behind a connection a browser keeps open. A request's headers are
read and passed over and its body is taken, up to 1 MiB, past which it is read no further and
refused; a connection that closes before its request is whole gets
no answer, and so does one whose headers run past 32 KiB. At most 64 connections are answered
at once. Query strings are percent-decoded, with `+` as a space.

## Who may ask

The server answers its own page, and programs on the computer. A request naming any host but
`localhost` or an IP address is refused, so another site cannot point its name here to read the
answers, and one sent by a page of another origin is refused, so another site cannot make or
generate worlds.

## Kept answers

Answers that take work are kept by what was asked, up to so many bytes, the oldest let go first.
