# Writing files

Whole files, one writer.

## Whole or not at all

A file takes its place whole, written beside it first, so a program stopped halfway, or a disk
that fills, leaves the old file.

## One at a time

A program takes a directory's lock to change it, and a second that tries is told to wait. The
lock ends with the program that holds it, however it ends.
