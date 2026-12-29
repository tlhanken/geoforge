---
id: RENDER
name: Preview Renders
tagline: RGB previews of products, derived maps, the sky, the weather and globes.
description: |
  The render feature draws products and derived views as RGB images for looking
  at a world, using other products for context, and wraps maps on lit globes.
---

# Preview Renders

Renders are for looking, not editing: hillshade under biomes, rivers and lakes over land,
plate outlines over plates.

Owned by `packages/rust/libs/store/render`.

## Responsibilities

- Render products and derived views with legends.
- Wrap a map on a lit globe.

## Design documents

- [Renders](design/renders.md)

## Requirement groups

- `GLOBES`
