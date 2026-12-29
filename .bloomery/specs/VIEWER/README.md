---
id: VIEWER
name: Viewer Area
tagline: A universe directory seen in a browser at every level.
description: |
  The viewer area serves a universe directory to a browser: the universe's
  galaxies, a galaxy's stars, a system and a body, generated from their
  addresses as they are opened, with search, nebulae and fictional materials.
---

# Viewer Area

Everything the page shows is worked out in Rust and served as plain data; the page in `web/`
only draws it with three.js.

## Features

- [Scenes and Server](SCENES/README.md): Scenes by address, textures, search and a local web server.
- [The Page](PAGE/README.md): What the browser page draws and does: navigation, search, every level, picking, making and generating.
- [Requests](HTTP/README.md): Who may ask the local server, and how much.
