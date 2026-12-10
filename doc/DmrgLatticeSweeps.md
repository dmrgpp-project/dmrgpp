# DMRG lattice sweeps

A **DMRG step** is one superblock calculation at a particular partition of
the lattice into a system block and an environment block.  DMRG++ records the
partition with a line of this form in `runFor*.cout`:

```text
LeftRightSuper [1.165]: finite: left-block basis=200, right-block basis=64 sites=5+3
```

The bracketed value is the elapsed time in seconds since the run began.  The
`sites=5+3` part identifies the step: the system has five sites and the
environment has three.  The basis sizes are useful diagnostics, but are not
the site counts.  For example, `build/runForinput3.cout`, produced from
`TestSuite/inputs/input3.ain`, has eight sites and prints the partitions below.

## New (non-restart) runs

A non-restart calculation first executes the infinite-DMRG growth phase.  On a
chain with an even total of `n` sites, its partitions grow symmetrically:

```text
2+2, 3+3, ..., n/2+n/2
```

They are printed as `Infinite` `LeftRightSuper` lines.  The initial one-site
system and environment blocks and the additions made on each side are not
separate DMRG steps; the printed partition after growth is the superblock on
which the diagonalization and truncation are performed.

`geometryallinsystem` in `SolverOptions` selects a different infinite-growth
partition.  The environment remains one site while the system grows:

```text
1+1, 2+1, 3+1, ..., (n - 1) + 1
```

After this growth phase, finite loops use the same directional movements
described below; the option changes only the infinite-loop breakup and the
partition from which the first finite loop begins.

DMRG++ then executes the finite loops.  A positive finite-loop length moves
**to the left**: it expands the system and shrinks the environment while
preserving the total number of sites:

```text
(n/2 + 1) + (n/2 - 1), ..., (n - 1) + 1
```

The environment is therefore never empty.  A negative finite-loop length
moves **to the right**: it expands the environment and shrinks the system,
returning through the centre and ending at:

```text
1 + (n - 1)
```

For `input3.ain` (`n = 8`), the growth phase ends at `4+4`; its resolved
finite loops are `3` and `-6`.  Consequently the first finite loop visits
`5+3`, `6+2`, and `7+1`, and the second visits `6+2`, `5+3`, `4+4`, `3+5`,
`2+6`, and `1+7`.  The corresponding `Finite loop number ... with l=...`
lines delimit those movements in the log.

## `FiniteLoops` and `restart`

`FiniteLoops` is an ordered list of finite movements.  Each row has a length,
a kept-state count, and a per-loop option field.  The sign of the length
selects the direction: positive means expand the system (move left), while
negative means expand the environment (move right).  The current input syntax
also accepts `@auto` for a length.  On a new symmetric run, DMRG++ resolves
successive `@auto` rows to the needed moves between the two edges.  It prints
the result near the start of the `.cout` file as `FiniteLoopLengths=[...]`.
See [FiniteLoopThirdEntry.md](FiniteLoopThirdEntry.md) for the third field.

With `restart` in `SolverOptions`, DMRG++ requires a restart file through
`RestartFilename` (or the restart-file form of `InfiniteLoopKeptStates`).  It
loads the saved system block, environment block, and final wavefunction, and
skips the infinite-DMRG growth phase.  It then starts the finite loops from
the saved partition.  Thus the first `FiniteLoops` movement and the resolution
of `@auto` are relative to the restart boundary rather than necessarily to
the middle of the lattice.  A restart log can therefore begin directly with a
`finite` `LeftRightSuper` line.

## Finding the slowest step

`scripts/largestDmrgStep.sh` takes one `.cout` file and writes exactly one
line: the `LeftRightSuper` record for the step with the greatest elapsed
interval, prefixed by that interval in seconds.  It measures each step from
its `LeftRightSuper` timestamp to the next such timestamp; the final step is
measured to the final timestamped line in the log.  For example:

```bash
scripts/largestDmrgStep.sh build/runForinput3.cout
```
