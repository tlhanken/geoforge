---
id: SCENES
name: Scenes and Server
tagline: Scenes by address, textures, search and a local web server.
description: |
  The scenes feature answers by address with the scene there, a body's maps as
  images, a search over what is made or near it, and serves them to the page.
---

# Scenes and Server

`geoforge-viewer DIR` opens a universe directory and serves it locally.

Owned by `packages/rust/bins/geoforge-viewer`.

## Responsibilities

- Show the universe, galaxy, stars, system and body levels.
- Give every body a true-colour face.
- Flag habitable systems among the stars.
- Show every kind of star.
- Show nebulae and fictional materials where they are.
- Find items by name or address.

## Design documents

- [Scenes](design/scenes.md)
- [Search and server](design/server.md)

## Requirement groups

- `SCENES`
- `SERVER`
