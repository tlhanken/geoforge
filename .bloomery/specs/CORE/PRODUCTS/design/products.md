# Products

What a product holds and how a generator is handed its inputs.

## Bags

A bag holds at most one product of each kind, typed by its identity, and can give one up.

## Generation context

A generator receives the body context, the grid and its seed. Each product's seed derives
from the world seed, the product and the owning key, so every product draws its own numbers.
