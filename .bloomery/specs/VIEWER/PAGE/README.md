---
id: PAGE
name: The Page
tagline: "What the browser page draws and does: navigation, search, every level, picking, making and generating."
description: |
  The page feature is the viewer's page in `web/`: it asks the server for the
  scene at an address and draws it with three.js, with breadcrumbs, search, a
  side panel of facts, picking, and buttons that make and generate worlds.
---

# The Page

The page works out nothing itself: every number and name comes from the server. Its tests
are Playwright suites in `packages/playwright/viewer`, run against the viewer serving
universe 42 with its default world generated and one fictional material listed.

Owned by `packages/rust/bins/geoforge-viewer`.

## Responsibilities

- Show the scene at the address in its link, and keep the link with the scene.
- Search names and addresses.
- Draw the universe, a galaxy, the stars around a system, a system and a body.
- Open what is clicked.
- Make and generate worlds on request.
- Paint generated worlds.

## Design documents

- [The page](design/page.md)

## Requirement groups

- `NAVIGATION`
- `SEARCH`
- `SKY`
- `PICKING`
- `SYSTEMS`
- `BODIES`
- `PAINTING`
- `NIGHT`
- `DATES`
- `WEATHER`
