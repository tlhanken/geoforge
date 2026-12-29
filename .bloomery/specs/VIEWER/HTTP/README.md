---
id: HTTP
name: Requests
tagline: Who may ask the local server, and how much.
description: |
  The requests feature reads one request a connection, refuses those of other
  sites and those without end, and answers it.
---

# Requests

Owned by `packages/rust/libs/viewer/http`.

## Responsibilities

- Read a request and answer it on its own connection.
- Refuse other sites.
- Limit what a request may cost.

## Design documents

- [Requests](design/requests.md)

## Requirement groups

- `REQUESTS`
