---
id: PRODUCTS
name: Products
tagline: What a product holds, a bag of products and the generator contract.
description: |
  The products feature defines the data each product holds, a bag that holds one
  product per kind, the surface entity types, and the contract every generator
  fills.
---

# Products

A product is the unit that is declared, stored, injected, exported and hashed: one field,
table, partition, network or timeline.

Owned by `packages/rust/libs/core/products`.

## Responsibilities

- Hold one product of each kind in a bag.
- Give each product its own seed through its generation context.

## Design documents

- [Products](design/products.md)

## Requirement groups

- `PRODUCTS`
