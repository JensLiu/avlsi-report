# How the placement algorithms work

This document explains the algorithms of the
[global-placement](https://github.com/JensLiu/global-placement) project: the
idea behind each one, the theory, an example with numbers, and where each part
is in the code.

| Part | What it explains |
|---|---|
| [1. Basics](#1-basics) | Cell, net, pin, macro, wire length: the words used everywhere |
| [2. Min-cut: the idea](#2-min-cut-the-idea) | Breuer's paper: cut lines, blocks, slots |
| [3. Dividing one block](#3-dividing-one-block-the-partitioning-problem) | Hypergraph, gain, locked vertices, dummies |
| [4. Kernighan-Lin (KL)](#4-kernighan-lin-kl) | Swaps two cells at a time |
| [5. Fiduccia-Mattheyses (FM)](#5-fiduccia-mattheyses-fm) | Moves one cell at a time |
| [6. The complete min-cut placer](#6-the-complete-min-cut-placer) | Quadrature, slice/bisection, repeated sweeps |
| [7. GORDIAN](#7-gordian) | Springs, matrices, centre of gravity |
| [8. RBSM](#8-rbsm) | Gradient steps with penalties |
| [9. Comparison](#9-comparison) | The ideas and the results side by side |
| [10. Paper and code](#10-where-the-code-differs-from-the-papers) | Where the code differs from the papers |
| [11. Word list](#11-word-list) | Every term in one line |

**How the algorithms belong together.** GORDIAN, min-cut and RBSM are three
different *placers*: each one gives every cell a position. KL and FM are not
placers. They solve one step inside min-cut: dividing one group of cells in two.

```text
placers:      GORDIAN            min-cut (Breuer)              RBSM
                                  |
order of cuts:            quadrature or slice/bisection
                                  |
divide one block:                KL or FM
```

**Sources.** The min-cut parts follow Breuer's paper and the RBSM part follows
Yue, Dai and Yu. For GORDIAN, KL and FM, the original papers were not
available when this was written: those parts follow the code, the derivation in
[`sections/gordian.tex`](sections/gordian.tex), and the generally known form of
the algorithms. What is said about the original GORDIAN comes from lecture slides
(reference 6). Check the original before you quote a detail as "the paper says".
The [full references](#references) are at the end.

The code links point to fixed versions: commit `a23bda1` of `main`, and commit
`5b503ad` of the `rbsm` branch for RBSM. The numbers in the KL, FM and min-cut
examples were calculated with the project's own code.

---

## 1. Basics

### 1.1 The words

| Word | Meaning | In the code |
|---|---|---|
| **Cell** (also *module*, *element*, *instance*) | A small rectangle with a logic function, such as a NAND gate. The placer chooses its position | [`ModuleRef`](https://github.com/JensLiu/global-placement/blob/a23bda1/src/database/module_ref.hpp#L15-L150) |
| **Pin** | A point on a cell where a wire connects. It has a fixed **offset** from the centre of its cell | [`PinRef`](https://github.com/JensLiu/global-placement/blob/a23bda1/src/database/pin_ref.hpp#L7-L57) |
| **Net** (Breuer: *signal*) | A group of pins that must be connected by wire. A net can have 2 pins or many | read from the design file |
| **Netlist** | All cells and all nets: what is connected to what | [`Netlist`](https://github.com/JensLiu/global-placement/blob/a23bda1/src/mincut/netlist.hpp#L11-L14) |
| **IO pin** | A connection of the chip to the outside, usually at the edge. It is fixed | |
| **Macro** | A large block, such as a memory. It is fixed, and no cell may be placed on it | [`Obstacle`](https://github.com/JensLiu/global-placement/blob/a23bda1/src/database/region.hpp#L32-L34) |
| **Movable / fixed** | Cells move; macros and IO pins do not | [`collect`](https://github.com/JensLiu/global-placement/blob/a23bda1/src/database/module_registry.hpp#L21-L67) |
| **Row** | The chip has horizontal rows, and every cell must stand in a row | |
| **Core area** | The part of the chip where cells may stand | [`make_core_region`](https://github.com/JensLiu/global-placement/blob/a23bda1/src/database/core_region.hpp#L8-L34) |

Cells are numbered from 0. The movable ones come first, so "is this cell
movable?" is just "is its number smaller than the number of movable cells?".

### 1.2 The problem

> **Given** the cells, the nets and the fixed pins, **find** a position for
> every cell, so that the wires are short and the cells do not overlap.

The two wishes work against each other. Without the second one, all connected
cells would stand on top of each other and the wires would have length 0. **The
main difference between the three placers is how they spread the cells out:**

- **Min-cut** gives each half of the chip only as many cells as it has room for.
- **GORDIAN** demands that the *average position* of a group of cells is in the
  middle of its region.
- **RBSM** adds a *penalty* for every overlap.

### 1.3 Measuring wire length: HPWL

The real wires are not known yet, so we estimate them. Draw the smallest
rectangle around all pins of a net. Its width plus its height is the
**half-perimeter wire length** (HPWL; Breuer writes ½P):

$$\text{HPWL}(n) = (x_{max} - x_{min}) + (y_{max} - y_{min})$$

```text
  y
  5 |  +--------B-----+     pins: A (1,2), B (4,5), C (6,1)
  4 |  |              |
  3 |  |              |     width  = 6 - 1 = 5
  2 |  A              |     height = 5 - 1 = 4
  1 |  +--------------C     HPWL   = 9
    +--------------------- x
       1  2  3  4  5  6
```

The total HPWL is the sum over all nets. All results in this project use it.

### 1.4 Global placement, then legalisation

These algorithms do **global** placement: good positions, but cells may still
overlap a little or stand beside a row. A **legaliser** (here OpenROAD's) then
moves each cell a short distance to a legal position. That is why the results
say "HPWL after legalisation".

---

## 2. Min-cut: the idea

*Paper: Melvin A. Breuer, "A Class of Min-Cut Placement Algorithms", 1977.*

### 2.1 What the paper proposes

Before this paper, placers made the total wire length as small as possible.
Breuer's point is that a short total is not the real goal. The real goal is that
the chip can be **routed**: that all wires fit. Routing fails where too many
wires must go through the same place, and usually that is the middle.

So he looks at lines across the chip. Draw a line `c`. If a net has cells on both
sides, at least one wire **must** cross the line:

```text
              c
      A ------|----- B       this net crosses c: it is "cut"
              |
      C --- D |              this net does not
              |
```

- `c` is a **cut line**.
- The **value** of the line, `v(c)`, is the number of nets it cuts.

`v(c)` is the *minimum* number of wires that must cross there, whatever the
router does. **Making `v(c)` small keeps the wires from crowding.** An algorithm
that does this is a **min-cut placement algorithm**.

In the code, [`count_crossings`](https://github.com/JensLiu/global-placement/blob/a23bda1/src/mincut/hypergraph.hpp#L47-L68) calculates
`v(c)`: for each net, it checks whether it has seen a cell on the left and one on
the right.

### 2.2 Three possible goals

A chip has many cut lines. The paper discusses three ways to combine them:

| Goal | Meaning | Paper's opinion |
|---|---|---|
| **Sum** of all `v(c)` | Keep the total small | Exactly the same as minimising HPWL (Theorem 1), so it brings nothing new |
| **Largest** `v(c)` | Keep the busiest line small | Useful, but difficult |
| **Sequential** | First make line 1 as good as possible. Keep that, then line 2, and so on | Quite easy, and good placements. **This is the one used** |

**Why Theorem 1 is true.** Put cells at distance 1 from each other, with a line
between every two columns and every two rows. A net that is 3 columns wide
crosses exactly 3 vertical lines. So its width is the number of vertical lines
it crosses, and its height the number of horizontal lines. Add up all nets: the
sum of all `v(c)` is the total HPWL.

You can check it with the result of the [example in 6.3](#63-a-complete-example):
the lines there have the values 3, 1, 3 and 5, in total 12, and the HPWL between
the cells is also 12.

**What the sequential goal means.** The order of the lines matters. The first
line gets the best result, because all cells are still free. Later lines have
less freedom, because a cell never goes back across an earlier line. So you
should start with the line that is most likely to be crowded, such as the middle.

### 2.3 Slots

Breuer does not work with exact positions. The chip (he says *carrier*) is
divided into **slots**: places for exactly one cell. Placement then means: give
every cell its own slot.

In the code, [`make_slot_grid`](https://github.com/JensLiu/global-placement/blob/a23bda1/src/mincut/make_slot_grid.hpp#L12-L51) makes the
slots:

1. A slot is as high as one row of the chip.
2. Its width is chosen so that there are about as many free slots as cells:
   `free area / (number of cells × row height)`.
3. A slot is **blocked** if a macro covers more than half of it.
4. If there are too few free slots, it adds a column and tries again.

**Example.** A chip of 12 × 4 with rows of height 1, a macro of 4 × 2 in the lower
left corner, and 30 cells:

```text
free area  = 12×4 - 4×2 = 40
slot width = 40 / (30 × 1) = 1.33   ->  12 / 1.33 = 9 columns

row 3  . . . . . . . . .
row 2  . . . . . . . . .        . free slot
row 1  # # # . . . . . .        # blocked by the macro
row 0  # # # . . . . . .        36 - 6 = 30 free slots for 30 cells
```

### 2.4 Blocks

A **block** is a rectangle of slots, together with the cells that must end up
inside it. It is the most important idea of the paper:

- At the start there is one block: the whole chip with all cells.
- A cut line divides a block into two smaller blocks, and **divides its cells
  over them**.
- When a block has only one free slot, its cell is placed.

```text
 +---------------+      +-------+-------+      +-------+-------+
 |               |      |       |       |      |  B2   |  B4   |
 |  B1: all      |  ->  |  B1   |  B2   |  ->  +-------+-------+  ->  ...
 |  cells        |      |       |       |      |  B1   |  B3   |
 +---------------+      +-------+-------+      +-------+-------+
```

Inside a block, the cells **do not have a position yet**. All we know is
"somewhere in this rectangle". Each cut makes that more exact.

| Paper | Code |
|---|---|
| Borders of the block, `Z` | [`SlotRange`](https://github.com/JensLiu/global-placement/blob/a23bda1/src/mincut/slot_grid.hpp#L12-L14): from column `col0` up to but not including `col1`, and the same for rows |
| Movable elements, `ME` | `cells` in [`Block`](https://github.com/JensLiu/global-placement/blob/a23bda1/src/mincut/block.hpp#L12-L15) |
| Available locations, `ALOC` | Not stored; counted by [`available`](https://github.com/JensLiu/global-placement/blob/a23bda1/src/mincut/slot_grid.hpp#L52-L61) |
| Fixed elements, `FE`, and their locations | Macros are blocked slots. Fixed pins are in the netlist |
| Dividing a block | [`split_block`](https://github.com/JensLiu/global-placement/blob/a23bda1/src/mincut/block.hpp#L17-L40) |

### 2.5 Where to cut

The paper uses two kinds of cut lines:

- A **bisection cut** divides the free slots as equally as possible.
- A **slice cut** cuts off a fixed number of slots, for example one row.

[`bisect`](https://github.com/JensLiu/global-placement/blob/a23bda1/src/mincut/slot_grid.hpp#L63-L90) finds the bisection line: it tries every
line and keeps the one with the most equal numbers of free slots. Blocked slots do
not count, so the line is not always in the middle. In the example of 2.3, the
best vertical line is after column 5 of 9: 14 free slots on the left and 16 on
the right.

### 2.6 The algorithm so far

This is the paper's Algorithm 2:

1. Choose a block, or a set of blocks.
2. Choose a cut line for it.
3. **Divide the cells over the two sides, so that as few nets as possible are cut.**
4. Make two new blocks.
5. Stop when every cell has its slot. Otherwise, go back to 1.

Step 3 is the difficult one. The next three chapters are about it.

---

## 3. Dividing one block: the partitioning problem

### 3.1 The question

> Given a block with its cells and a cut line: which cells go left and which go
> right, so that the number of cut nets is as small as possible? Each side can
> only take as many cells as it has free slots.

Trying everything is impossible. 20 cells can be divided into two halves of 10 in
184,756 ways; 513 cells (our smallest design) in more than 10^150 ways. So KL and
FM are **heuristics**: they start with some division and improve it step by step.
They find a good answer, but not always the best one.

### 3.2 Graph and hypergraph

In a normal **graph**, a line connects exactly two points. But a net can connect
five cells. So we need a **hypergraph**, where a "line" can connect any number of
points. Here the points (*vertices*) are the cells, and the lines are the nets.

[`Hypergraph`](https://github.com/JensLiu/global-placement/blob/a23bda1/src/mincut/hypergraph.hpp#L10-L43) stores it in two directions,
because both questions are asked all the time:

- `cells_of(net)`: which cells are on this net?
- `nets_of(cell)`: which nets is this cell on?

A net counts as cut **once**, however many cells it has on each side.

### 3.3 Gain: is it good to move this cell?

The **gain** of a cell is how much the cut gets smaller if only that cell moves to
the other side. Positive is good.

You can find it per net. Count the cells of the net on the same side as our cell
(*including* the cell itself) and on the other side:

| Same side | Other side | What happens if the cell moves | Gain |
|---|---|---|---|
| 1 (only our cell) | 1 or more | The net is not cut any more | **+1** |
| 2 or more | 0 | The net becomes cut | **−1** |
| 2 or more | 1 or more | It was cut, and it stays cut | 0 |
| 1 | 0 | A net with one cell; it can never be cut | 0 |

The gain of the cell is the sum over its nets:
[`gain`](https://github.com/JensLiu/global-placement/blob/a23bda1/src/mincut/gkl.hpp#L11-L31).

```text
  left  |  right
        |              net {A,B}:    A is alone on the left    +1
   A    |    B         net {A,C}:    both left, not cut        -1
   C    |    D         net {A,B,D}:  A is alone on the left    +1
        |                                          gain(A)  =  +1
```

KL's original paper is about normal graphs and calls this number **D**: the
number of connections to the other side minus those to the own side. It is the
same idea: for nets of two cells, both give the same number.

### 3.4 Cells outside the block

A block is not alone. Its cells also have nets to cells and pins **outside** it.
If a cell is connected to a pin at the left edge of the chip, it should go to the
left half. If we ignored that, every block would be solved as if the rest of the
chip did not exist.

Breuer's solution: put everything outside into two fixed groups, `F'` (left of the
line) and `F''` (right of the line). The code adds **two extra vertices** to the
hypergraph: "outside left" and "outside right". They are **locked**: they never
move, but they count when a net is checked.

[`make_block_graph`](https://github.com/JensLiu/global-placement/blob/a23bda1/src/mincut/block_problem.hpp#L35-L81) builds this small
hypergraph. For everything on a net of the block:

| What is on the net? | It becomes |
|---|---|
| A cell in this block | Its own vertex |
| A fixed pin left of the line | Outside left |
| A fixed pin right of the line | Outside right |
| A cell whose block is completely left or right of the line | Outside left or right |
| A cell whose block is crossed by the line | Ignored: we don't know its side yet |

The last two rows are decided by [`side_of`](https://github.com/JensLiu/global-placement/blob/a23bda1/src/mincut/block.hpp#L43-L55). For a
horizontal cut, "left" means *below* and "right" means *above*.

**Example.** Block {A, B} is cut vertically, and there are two nets:

- Net 1 connects A, B and a pin at the left edge → `{A, B, outside left}`
- Net 2 connects B and C, and C is already in a block on the left → `{B, outside left}`

One cell must go left and one right. Net 1 will be cut in both cases. Net 2 is
only cut if B goes right. So **B goes left and A goes right**, and that is decided
completely by things outside the block. This really happens in the
[example in 6.3](#63-a-complete-example).

Today this technique is usually called *terminal propagation*.

### 3.5 Dummies: empty slots

A block can have more free slots than cells. The paper then adds **dummy**
elements: cells without nets, so that the number of cells is equal to the number
of slots. Dummies have gain 0.

This is a nice trick. **Swapping a cell with a dummy is the same as moving the
cell to an empty slot**, so the algorithm needs no special rule for empty slots.

The vertices of a block problem are therefore always in this order:

```text
 0 ... n-1          n               n+1              n+2 ...
 the cells      outside left    outside right     the dummies
                 (locked)         (locked)
```

### 3.6 The first division

KL and FM *improve* a division, so they need one to begin with. The paper only
says that a constructive method gives much better results than a random one, not
which method. Ours is [`grown_sides`](https://github.com/JensLiu/global-placement/blob/a23bda1/src/mincut/block_problem.hpp#L98-L137):

1. Start with "outside left" on the left and everything else on the right.
2. Find the cell on the right with the most nets to the left side. Move it left.
3. Repeat until the left side is full. If there are no cells left, use dummies.

So the left group *grows* from the left edge, along the nets.

---

## 4. Kernighan-Lin (KL)

*Paper: B. W. Kernighan and S. Lin, "An Efficient Heuristic Procedure for
Partitioning Graphs", 1970. Breuer uses it with two extensions and calls it the
"Generalized Kernighan-Lin procedure" (GK-L).*

### 4.1 The idea

Both sides must keep the same number of cells. So KL **swaps** two cells, one from
each side: the balance can never go wrong.

The simple way is to do the best swap, and repeat until no swap helps. But that
gets stuck quickly. Sometimes the first step does not help, and only the second
one does. **KL's important idea is to continue anyway, and to look back
afterwards.**

### 4.2 One pass

1. Find the best swap among the cells that are not locked, **even if its gain is
   zero or negative**.
2. Do it on a copy, and **lock** both cells.
3. Repeat until one side has no unlocked cells.
4. Look back at the total gain after each swap. Keep the swaps up to the best
   moment, and forget the rest.

```text
total gain
     |          *               the best moment: keep the swaps until here
     |        /   \
     |       /     \   .
   0 | *    /       \ /  \ *    the end: everything has been swapped
     |  \  /
     |   *                -->   swaps
```

Locking makes sure that the pass ends, and that it does not swap the same two
cells back and forth. At the end of a full pass, everything has been swapped.
That is the same division as the beginning with left and right exchanged, so the
total is 0 again (if no nets lead outside the block).

**Repeat the passes** until a pass finds nothing better. The cut never gets
worse, because a pass only keeps swaps with a positive total.

| Step | Code |
|---|---|
| Gain of one swap | [`swap_gain`](https://github.com/JensLiu/global-placement/blob/a23bda1/src/mincut/gkl.hpp#L34-L59) |
| Find the best swap | [`best_swap`](https://github.com/JensLiu/global-placement/blob/a23bda1/src/mincut/gkl.hpp#L68-L104) |
| One pass | [`kl_pass`](https://github.com/JensLiu/global-placement/blob/a23bda1/src/mincut/gkl.hpp#L108-L133) |
| Repeat the passes | [`gkl`](https://github.com/JensLiu/global-placement/blob/a23bda1/src/mincut/gkl.hpp#L141-L154) |

### 4.3 The gain of a swap

If a and b change places, the gain is *almost* `gain(a) + gain(b)`. But a net that
contains **both** needs a correction. Take a net with only the cells a and b, on
different sides:

- If a moves, the net is not cut any more: +1.
- If b moves, the net is not cut any more: +1.
- If **both** move, they are on different sides again. The real gain is 0, not 2.

So:

$$\text{gain}(a \leftrightarrow b) = \text{gain}(a) + \text{gain}(b) - \text{shared}(a,b)$$

`shared` looks at every net with both cells. It adds 1 if a is alone on its side,
and 1 if b is alone on its side. For normal graphs, this is the well-known
formula $g = D_a + D_b - 2c_{ab}$.

### 4.4 Example

Six cells in two natural groups, {A, B, C} and {D, E, F}. The nets are:

```text
{A,B} {B,C} {A,C} {A,B,C}       inside the first group
{D,E} {E,F} {D,F}               inside the second group
{C,D}                           the only connection between them
```

The best division is clearly ABC | DEF, with 1 cut net. We start with C and D
exchanged: **ABD | CEF**, with 6 cut nets. The gains are:

| A | B | C | D | E | F |
|---|---|---|---|---|---|
| 0 | 0 | 4 | 3 | 0 | 0 |

C has gain 4: it is alone on the right in `{B,C}`, `{A,C}`, `{A,B,C}` and `{C,D}`.

**Pass 1**

| Swap | Calculation | Gain | Total | Division | Cut |
|---|---|---|---|---|---|
| D ↔ C | 3 + 4 − 2 | **5** | **5** | ABC \| DEF | **1** |
| A ↔ E | | −5 | 0 | BCE \| ADF | 6 |
| B ↔ F | | 0 | 0 | CEF \| ABD | 6 |

The −2 is the net `{C,D}`: both cells are alone on their side, and after the swap
it is still cut. The best total is 5, after the first swap. So KL keeps only that
one.

**Pass 2** finds nothing better than 0, so KL stops with cut 1.

### 4.5 How the best swap is found quickly

With 1,000 cells on each side there are a million pairs. But `shared` is never
negative, so `gain(a) + gain(b)` is always **at least** the real gain.

`best_swap` uses that. It sorts both sides by gain, highest first, and tries the
pairs in that order. As soon as `gain(a) + gain(b)` is not higher than the best
real gain so far, the remaining pairs cannot be better, and it stops.

Even so, KL stays slow. For **every** swap, it calculates all gains again and
sorts again. One pass over n cells needs about n/2 swaps, so the work grows at
least with n². On `bp`, with 212,263 cells, KL takes 104 minutes and FM about one.

---

## 5. Fiduccia-Mattheyses (FM)

*Paper: C. M. Fiduccia and R. M. Mattheyses, "A Linear-Time Heuristic for
Improving Network Partitions", 1982.*

### 5.1 What is different from KL

FM keeps KL's best idea: continue through bad steps, lock, and look back. It
changes three things:

| | KL | FM |
|---|---|---|
| One step | Swap **two** cells | Move **one** cell |
| Balance | Always exact | May be a little wrong during the pass |
| Gains after a step | All calculated again | Only the cells on the nets of the moved cell |

**Why one cell is so much cheaper:** KL has to search a good *pair*, while FM only
needs the best *cell* on each side. And if the cells are kept sorted by gain, the
best one is simply the first.

The title promises linear time: the work of one pass grows in proportion to the
size of the netlist (the total number of pins).

### 5.2 Balance

If cells may move alone, the algorithm could put everything on one side. The cut
would be 0, and the result useless. So FM needs a **balance rule**.

The original paper limits the total *size* of the cells on each side. Ours is
simpler, because every cell takes one slot: **during a pass, a side may have one
cell too many, but a division is only accepted when the balance is exact.**

`balance` in the code counts it:

| `balance` | Meaning | Allowed next move |
|---|---|---|
| 0 | Exact | From either side |
| 1 | One cell too many went right | Only right → left |
| −1 | One cell too many went left | Only left → right |

So after every two moves, the balance is exact again. It looks like a swap, but
the second cell is chosen *after* the first one has moved, with the new gains.

### 5.3 One pass

1. Calculate the gain of every cell.
2. Take the best free cell on the left and the best on the right. Leave out a side
   that the balance does not allow. Of the two, take the higher gain.
3. Move it, **lock** it for the rest of the pass, and update the gains around it.
4. If the balance is exact and the total is the best so far, remember this moment.
5. Repeat from 2 until no cell can move.
6. Keep only the moves up to the best moment.

| Step | Code |
|---|---|
| Count the cells of each net on both sides | [`count_sides`](https://github.com/JensLiu/global-placement/blob/a23bda1/src/mincut/fm.hpp#L19-L34) |
| Starting gains | [`initial_gains`](https://github.com/JensLiu/global-placement/blob/a23bda1/src/mincut/fm.hpp#L36-L44) |
| The free cells, sorted by gain | [`FreeCells`](https://github.com/JensLiu/global-placement/blob/a23bda1/src/mincut/fm.hpp#L61-L97) |
| Move one cell and update its neighbours | [`move_cell`](https://github.com/JensLiu/global-placement/blob/a23bda1/src/mincut/fm.hpp#L100-L131) |
| One pass | [`fm_pass`](https://github.com/JensLiu/global-placement/blob/a23bda1/src/mincut/fm.hpp#L133-L181) |
| Repeat the passes until nothing improves | [`fm`](https://github.com/JensLiu/global-placement/blob/a23bda1/src/mincut/fm.hpp#L184-L197) |

### 5.4 Example

The same cells and nets as in 4.4, starting from ABD | CEF with 6 cut nets.

**Pass 1**

| Move | Gain | Total | Balance | Division | Cut |
|---|---|---|---|---|---|
| C → left | 4 | 4 | −1 | ABCD \| EF | 2 |
| D → right | **1** | **5** | **0** | **ABC \| DEF** | **1** |
| E → left | −2 | 3 | −1 | ABCE \| DF | 3 |
| A → right | −3 | 0 | 0 | BCE \| ADF | 6 |
| B → right | 0 | 0 | 1 | CE \| ABDF | 6 |
| F → left | 0 | 0 | 0 | CEF \| ABD | 6 |

Three things to notice:

- **The gain of D changed from 3 to 1** when C moved. Before, `{C,D}` was cut, and
  moving D would repair it. Now C and D are together, and moving D cuts it again.
  That is what KL's `shared` correction is for. FM does not need a correction,
  because it updates the gains between the two moves.
- After the first move, the total is 4, but the balance is −1. That division is
  **not accepted**: the left side has 4 cells and only 3 slots.
- The best accepted moment is after 2 moves, with total 5. The rest is forgotten.

**Pass 2** finds nothing better, so FM stops with cut 1, the same as KL.

### 5.5 Why it continues when nothing improves

Take 8 cells, ABCD | EFGH, with the nets `{A,C}`, `{E,G}` and `{B,D,G}`. Only
`{B,D,G}` is cut. To repair it, **both** B and D must move to the right:

| Move | Gain | Total | Balance | Cut |
|---|---|---|---|---|
| B → right | 0 | 0 | 1 | 1 |
| F → left | 0 | 0 | 0 | 1 |
| D → right | **1** | 1 | 1 | **0** |
| H → left | 0 | **1** | 0 | **0** |

The first move brings nothing: D is still on the left, so the net stays cut. An
algorithm that only accepts improvements would stop right at the beginning. FM and
KL continue, and two steps later the net is repaired.

Such a situation, where no single step helps but several together do, is a **local
minimum**. KL and FM can leave small ones, but not all of them.

### 5.6 Updating the gains

When a cell moves, only the gains of cells **on its nets** can change. And not
even all of those nets matter. Look at the table in 3.3: a gain only depends on
whether a cell is *alone* on its side, or whether the other side is *empty*. In a
net with 10 cells left and 10 right, one move changes no gain at all.

A net where a move can change something is called **critical**. In `move_cell`,
after the move:

> If at least 2 cells are still on the old side **and** at least 3 are on the new
> side, skip the net.

For the other nets, the code calculates the gain of each cell again.

### 5.7 The sorted cells

`FreeCells` has two sorted sets, one per side. The order is
[`HighestGainFirst`](https://github.com/JensLiu/global-placement/blob/a23bda1/src/mincut/fm.hpp#L52-L58): the highest gain first, and with
equal gains the lowest cell number. The second rule makes the result the same in
every run.

The original FM uses **buckets** instead: one list for every possible gain. That
finds and moves a cell in constant time. A sorted set needs a little more (it
grows with log n), but it is shorter and easier to understand. Because of this,
and because gains are calculated again instead of adjusted, our version is not
strictly linear. In practice it is fast enough: about a minute for `bp`.

---

## 6. The complete min-cut placer

### 6.1 Cutting one block

[`cut_block_at`](https://github.com/JensLiu/global-placement/blob/a23bda1/src/mincut/block_problem.hpp#L139-L166) puts chapters 2 to 5
together:

1. Count the free slots on both sides of the line, and the number of dummies.
2. Build the small hypergraph with the outside vertices (3.4).
3. Make the first division (3.6).
4. Improve it with KL or FM, chosen in
   [`partition`](https://github.com/JensLiu/global-placement/blob/a23bda1/src/mincut/partition.hpp#L12-L17).
5. Divide the block.

### 6.2 Quadrature

**Cut all blocks vertically, then all blocks horizontally, then vertically again,
until every cell has its own slot.** The paper recommends it for chips that are
crowded in the middle: the first two lines go through the middle, and the first
lines get the best result.

[`quadrature`](https://github.com/JensLiu/global-placement/blob/a23bda1/src/mincut/quadrature.hpp#L68-L83) starts with one block, and
[`cut_until_done`](https://github.com/JensLiu/global-placement/blob/a23bda1/src/mincut/quadrature.hpp#L17-L66) does the work.

**Repeated sweeps** (the paper's "iterative mode"). The blocks of one round are
cut one after the other. When the first block is cut, we don't know yet where the
cells of the other blocks go: they are *ignored*, as in the last row of the table
in 3.4. After the round we do know. So all blocks are improved again with the new
information, until nothing changes, at most 10 times. That is
[`recut_block`](https://github.com/JensLiu/global-placement/blob/a23bda1/src/mincut/block_problem.hpp#L180-L218): it joins the two halves,
starts from the division they have now, and runs KL or FM again.

| Paper, Algorithm 3 | Code |
|---|---|
| Step 1: find a bisection line; note it if there is none | `bisect`, called in [`cut_block`](https://github.com/JensLiu/global-placement/blob/a23bda1/src/mincut/block_problem.hpp#L168-L178) |
| Step 2.2: build the fixed sets `F'` and `F''` | `make_block_graph` |
| Step 2.4: first time, make an initial division | `grown_sides` |
| Step 2.5: later times, start from the last division | `recut_block` |
| Steps 2.6 and 2.7: run GK-L and save the result | `partition` |
| Step 3: repeat if something changed | the `sweep` loop in `cut_until_done` |

### 6.3 A complete example

Eight cells A to H on 4 × 2 slots, with a fixed pin in each corner:

```text
pin TL (0,2) +----+----+----+----+ pin TR (4,2)
             |    |    |    |    |
             +----+----+----+----+
             |    |    |    |    |
pin BL (0,0) +----+----+----+----+ pin BR (4,0)

nets:  1 {A,B,TL}   2 {B,C}   3 {A,C,D}   4 {C,D,BL}   5 {D,E}
       6 {E,F}      7 {F,G,TR}   8 {E,G,H}   9 {G,H,BR}
```

**Round 1, vertical line in the middle.** The first division grows from the left
pins and finds {A,B,C,D} immediately. Only net 5 is cut, and FM cannot improve
that:

```text
   A B C D  |  E F G H        v = 1
```

**Round 1, horizontal line, left block {A,B,C,D}.** The nets become:

| Net | In this problem | Why |
|---|---|---|
| 1 | {A, B, *above*} | Pin TL is above the line |
| 2 | {B, C} | |
| 3 | {A, C, D} | |
| 4 | {C, D, *below*} | Pin BL is below the line |
| 5 | {D} | E is in a block that the line crosses, so it is ignored |

A and B are pulled up, C and D down. The right block goes the same way:

```text
   A B  |  E F
   -----+-----
   C D  |  G H
```

**Round 2, vertical lines.** Block {C,D} goes first: C left, D right. Then block
{A,B}:

- Net 1 `{A, B, outside left}` is cut in both cases.
- Net 2 is now `{B, outside left}`, because C has gone left. So B wants to go left.

This is the example of 3.4. The final result:

```text
   B  A  |  E  F
   ------+------         HPWL 16, including the pins
   C  D  |  H  G
```

The values of the four lines are v(x=1) = 3, v(x=2) = 1, v(x=3) = 3 and
v(y=1) = 5. You can see the sequential goal here: the first line, x = 2, has by
far the best value.

With KL instead of FM, the same example gives 15. Such small differences go in
both directions: neither of the two is always better.

### 6.4 Slice/bisection

**First cut off one row at a time, from the bottom to the top. Then divide each
row with vertical bisection cuts.**

```text
 quadrature:                    slice/bisection:
 +---+---+---+---+              +---------------+
 |   |   |   |   |              |  rest         |
 +---+---+---+---+              +---------------+ <- third cut
 |   |   |   |   |              |  row 2        |
 +---+---+---+---+              +---------------+ <- second cut
 |   |   |   |   |              |  row 1        |
 +---+---+---+---+              +---------------+ <- first cut
```

According to the paper, it is best for chips with many connections at the edge. In
the code it is [`slice_bisection`](https://github.com/JensLiu/global-placement/blob/a23bda1/src/mincut/slice_bisection.hpp#L13-L42). The rows
are cut off with `cut_block_at`, without repeated sweeps, as in the paper.

**Why it is worse for our designs.** When the first row is cut off, the algorithm
only looks at how many nets leave that row. Where the cells are *in the row*
comes much later. Connected cells often end up in the same row, far from each
other. A row is very wide and only one cell high, so wires become long. In the
small example above, slice/bisection gives HPWL 22 instead of 16. On the real
designs, the difference is 13 % for `gcd`, 59 % for `picorv32` and 88 % for `bp`.

### 6.5 From slots to positions

At the end, every cell has a range with one free slot.
[`cell_positions`](https://github.com/JensLiu/global-placement/blob/a23bda1/src/mincut/quadrature.hpp#L85-L98) takes the centre of that slot.
[`run`](https://github.com/JensLiu/global-placement/blob/a23bda1/src/mincut/solver.hpp#L30-L51) in `solver.hpp` shows the complete order:
chip area → slots → netlist → cuts → positions.

---

## 7. GORDIAN

*Paper: J. M. Kleinhans, G. Sigl, F. M. Johannes and K. J. Antreich, "GORDIAN:
VLSI Placement by Quadratic Programming and Slicing Optimization", 1991.*

The complete derivation of the formulas is in
[`sections/gordian.tex`](sections/gordian.tex). This chapter explains what they
mean.

### 7.1 The idea

Think of every wire as a **spring** that pulls two cells together. The fixed pins
at the edge are nails. Let everything go: the cells move until all forces are in
balance. That position can be *calculated exactly*, by solving a system of
linear equations.

The problem is that most cells end up in a heap in the middle, because springs
know nothing about overlap. So GORDIAN adds a rule, little by little:

1. Solve for all cells.
2. Divide the chip and the cells into two regions.
3. Solve **for all cells again**, now with the rule: *the average position of the
   cells of each region must be the centre of that region.*
4. Divide the regions again, and repeat.

**The important difference from min-cut:** min-cut solves one block at a time, and
a decision is final. GORDIAN solves for **all cells together** in every round.
Dividing only adds rules; it does not make separate problems.

```text
 1. solve          2. divide         3. solve again       4. divide again ...
 +-----------+     +-----+-----+     +-----+-----+        +-----+-----+
 |           |     |     |     |     |  .  | .   |        | .   |  .  |
 |    ::.    |     |    :|:.   |     | .:. | ::. |        +-----+-----+
 |    :::    |     |    :|::   |     |  :  | .:  |        | ::  | .:  |
 +-----------+     +-----+-----+     +-----+-----+        +-----+-----+
```

The loop is [`run`](https://github.com/JensLiu/global-placement/blob/a23bda1/src/gordian/solver.hpp#L65-L81): `solve_partition__`, check
whether to stop, `region_partition_advance__`, and change the direction.

### 7.2 The cost: squared distance

The energy of a spring grows with the **square** of its length. So GORDIAN does
not minimise HPWL, but the sum of squared distances:

$$\Phi = \tfrac{1}{2} \sum_{\text{nets } n} w_n \sum_{\text{pins } p \in n} \left[ (x_p - x_n)^2 + (y_p - y_n)^2 \right]$$

Here $x_p$ is the position of a pin, and $(x_n, y_n)$ is the centre of the net.

**Why squares?** Because the derivative of a square is linear. At the minimum, all
derivatives are 0, and that gives linear equations. If every cell is
connected to something fixed, directly or through other cells, there is exactly one
solution, and it is the real minimum. HPWL has corners and flat parts, so it cannot be solved
like that.

**The disadvantage:** one wire of length 10 costs as much as 100 wires of length 1.
So the result has few long wires, but that is not the same as a small HPWL.

x and y do not influence each other, so the program solves two separate problems
with the same matrix. From here on, only x is shown.

### 7.3 From nets to springs between cells

The net centre $x_n$ is an extra unknown, but it is easy to remove. For fixed
pins, the best centre is simply their average. If you fill that in, the centre
disappears and only the distances between pairs of pins remain:

$$\sum_{p} (x_p - x_n)^2 = \frac{1}{|P|} \sum_{\text{pairs } p,q} (x_p - x_q)^2$$

$|P|$ is the number of pins. So **a net with |P| pins is the same as a spring
between every pair of its pins, each with strength 1/|P|**. This is called the
*clique model*.

**Example.** A net with pins at 0, 3 and 9. The centre is 4.

- To the centre: 4² + 1² + 5² = 16 + 1 + 25 = **42**
- Between pairs: (3² + 6² + 9²) / 3 = (9 + 36 + 81) / 3 = **42**

Dividing by |P| is important: a net with 100 pins has 4,950 pairs, and without it
large nets would dominate everything.

In the code, this is [`net_contribution_parallel__`](https://github.com/JensLiu/global-placement/blob/a23bda1/src/gordian/global_parameter_builder.hpp#L252-L297):
`e` is the weight $w_n / |P|$. If a cell has several pins on a net, the strength is
multiplied by the number of pins on both cells.

### 7.4 The matrix

All springs together are written as:

$$\Phi = \tfrac{1}{2}\, x^T C\, x + b^T x + \text{constant}$$

- `C` says which cells are connected, and how strongly:
  - outside the diagonal: $C_{ij}$ = −(total strength between i and j)
  - on the diagonal: $C_{ii}$ = the sum of all strengths of cell i, **also to fixed
    pins**
- `b` is the pull of everything that does not move:
  - **Fixed pins and macros.** Their position is known, so strength × position
    becomes a constant.
  - **Pin offsets.** A pin is usually not in the centre of its cell. That moves
    the ideal position a little.

Most cells are not connected, so almost all of `C` is 0. The code only stores the
other numbers (a *sparse* matrix).

| Part | Code |
|---|---|
| Add up all nets, on several processor cores | [`build_full_C_b_parallel__`](https://github.com/JensLiu/global-placement/blob/a23bda1/src/gordian/global_parameter_builder.hpp#L185-L249) |
| Move the fixed cells from `C` to `b` | [`build_movable_C_b__`](https://github.com/JensLiu/global-placement/blob/a23bda1/src/gordian/global_parameter_builder.hpp#L299-L332) |
| The result: `C`, `bx`, `by` | [`MovableSystem`](https://github.com/JensLiu/global-placement/blob/a23bda1/src/gordian/movable_system.hpp#L7-L28) |

`C` and `b` are built **once**. Only the rules for the regions change per round.

**Without rules**, the minimum is where the derivative is 0: $C x = -b$.

**Example.** Four cells in a line, with a pin at 0 and one at 110. Both a and b are
connected to the left pin:

```text
 pin 0 ---- a ---- b ---- c ---- d ---- pin 110       every net has 2 pins,
   \_______________/                                  so every strength is 1/2
```

$$C = \begin{pmatrix} 1 & -\frac12 & 0 & 0 \\ -\frac12 & \frac32 & -\frac12 & 0 \\ 0 & -\frac12 & 1 & -\frac12 \\ 0 & 0 & -\frac12 & 1 \end{pmatrix} \qquad b = \begin{pmatrix} 0 \\ 0 \\ 0 \\ -55 \end{pmatrix}$$

- b has three springs: $3 \times \frac12 = \frac32$ on the diagonal.
- Only d is connected to the pin at 110: $b_d = -\frac12 \times 110 = -55$.

The solution is **a = 10, b = 20, c = 50, d = 80**. Check cell b: it is connected to
0, 10 and 50, and the average of those is 20. **Without rules, every cell stands
at the weighted average of its neighbours.**

The average of all four is 40, but the centre of the chip is 55. The cells are
too far to the left, because the left pin has two springs.

### 7.5 The centre-of-gravity rule

For each region: the average position of its cells, weighted by area, must be the
centre of the region:

$$\frac{\sum_{i \in r} S_i\, x_i}{\sum_{i \in r} S_i} = \bar{x}_r$$

$S_i$ is the area of cell i, and $\bar{x}_r$ is the centre of region r.

This does **not** forbid overlap, and it does **not** keep the cells inside their
region. It only says where their middle is. Every division adds rules, so the
cells are spread out more and more evenly.

**Solving with rules.** You could use Lagrange multipliers, but GORDIAN uses a
simpler trick. A rule about an average means that one cell is not free. With
equal areas: if the average of four cells must be 55, and you know b, c and d,
then a = 220 − b − c − d.

So in every region, **one cell is calculated from the others**. The code calls it
the *representative*. The others are *free*. In matrix form:

$$x = Z u + x_0$$

- `u`: the positions of the free cells only
- `Z`: how each cell follows from the free cells
- `x0`: the constant part

Put that into the cost function, and the rules are gone. What remains is a smaller
problem without rules:

$$(Z^T C Z)\, u = -d, \qquad d = Z^T (C x_0 + b)$$

**Example, continued.** One region, centre 55, equal areas, a is the
representative:

$$Z = \begin{pmatrix} -1 & -1 & -1 \\ 1 & 0 & 0 \\ 0 & 1 & 0 \\ 0 & 0 & 1 \end{pmatrix} \qquad x_0 = \begin{pmatrix} 220 \\ 0 \\ 0 \\ 0 \end{pmatrix}$$

The first row is a = 220 − b − c − d. The other rows say b = b, c = c and d = d.
The solution is **a = 22, b = 33.8, c = 69.4, d = 94.8** (rounded), and the average is now 55.

| Part | Code |
|---|---|
| Choose the representative (the first cell of the region) | [`representative`](https://github.com/JensLiu/global-placement/blob/a23bda1/src/database/region.hpp#L58-L69) |
| Number the free cells | [`build_free_id__`](https://github.com/JensLiu/global-placement/blob/a23bda1/src/gordian/constraint_system_builder.hpp#L30-L46) |
| Build `Z`, `x0` and `d` | [`build_Z_dx_dy__`](https://github.com/JensLiu/global-placement/blob/a23bda1/src/gordian/constraint_system_builder.hpp#L48-L118) |

### 7.6 Solving the equations

With 200,000 cells, normal elimination is too slow. The code uses the **conjugate
gradient** method (CG): start with a guess, calculate how wrong it is, and improve
it step by step until the error is small enough. It is suitable because the matrix
is symmetric and its energy has one lowest point.

Two details make it fast:

- **The matrix $Z^T C Z$ is never built.** It would have many more non-zero
  numbers than `C`. CG only needs "matrix × vector", and that can be done in three
  cheap steps: first `Z`, then `C`, then `Zᵀ`. That is
  [`scale_add_to`](https://github.com/JensLiu/global-placement/blob/a23bda1/src/gordian/reduced_hessian.hpp#L56-L60).
- **Warm start.** The first guess is the solution of the last round.

[`solve`](https://github.com/JensLiu/global-placement/blob/a23bda1/src/gordian/constraint_system_solver.hpp#L23-L74) solves x and y, and then
calculates the representatives with $x = Zu + x_0$.

### 7.7 Dividing a region

[`naive_find_split__`](https://github.com/JensLiu/global-placement/blob/a23bda1/src/database/region.hpp#L180-L220):

1. **Sort** the cells of the region by their solved position: by x for a vertical
   cut, by y for a horizontal one.
2. Divide the list where both parts have about the same **cell area**.
3. Place the line so that each part gets space in proportion to its cell area. If
   the left cells have 48 % of the area, the left region gets 48 % of the space.

The solution already has connected cells close to each other, so cells that belong
together usually stay together.

**The original GORDIAN also looks at the cut nets.** It calculates how many nets are
cut for different positions in the sorted list, and chooses a good one, not always
the one closest to half the area. That is the min-cut idea of chapter 2 inside
GORDIAN. Our code always takes the position closest to half. This could be a good
improvement to try, because [`count_crossings`](https://github.com/JensLiu/global-placement/blob/a23bda1/src/mincut/hypergraph.hpp#L47-L68)
already exists.

**Example, continued.** The sorted order is a, b | c, d. The line is at 55, so the
centres are 27.5 and 82.5. There are now two rules, and two representatives:

| | a | b | c | d | Average | Cost |
|---|---|---|---|---|---|---|
| No rules | 10 | 20 | 50 | 80 | 40 | 825 |
| One region | 22 | 33.8 | 69.4 | 94.8 | 55 | 977.3 |
| Two regions | 21.5 | 33.5 | 69.8 | 95.2 | 27.5 and 82.5 | 977.6 |

The cost goes up with every rule. That is the price for spreading the cells out.

**When it stops:** when no region has more than 5 cells, or after 20 divisions
([`termination_condition__`](https://github.com/JensLiu/global-placement/blob/a23bda1/src/gordian/solver.hpp#L83-L90)).

### 7.8 Macros

The centre of a region is wrong if a macro covers part of it: the rule would pull
the cells onto the macro. So the code uses the **free** area:

- The target is the centre of gravity of the free area:
  [`get_centre_xy`](https://github.com/JensLiu/global-placement/blob/a23bda1/src/database/region.hpp#L87-L103).
- The line divides the *free* area in proportion:
  [`find_cut__`](https://github.com/JensLiu/global-placement/blob/a23bda1/src/database/region.hpp#L226-L253). It finds the line by trying the
  middle, and then the middle of the correct half, 60 times.

**Example.** The chip of 2.3: 12 × 4, with a macro of 4 × 2 in the lower left
corner. The middle is (6, 2), but the centre of the free area is **(6.8, 2.2)**. For
two equal halves, the line is not at x = 6 but at **x = 7**: on the left
7 × 4 − 8 = 20, and on the right 5 × 4 = 20.

This is an addition of this project. It can be switched off with
`GORDIAN_MACRO_AWARE` in `commmon.h`, but then min-cut doesn't compile, because it
uses the same code for the macros.

### 7.9 The last step

The original ends with a *final placement*. When only a few cells are left in each
region, standard cells are assigned to rows, and large blocks of different sizes
are arranged with the "slicing optimization" from the title. This project has
neither: OpenROAD's legaliser does that work.

---

## 8. RBSM

*Paper: Y.-S. Yue, Y.-H. Dai and H. Yu, "An Efficient Stochastic Optimization
Method for Global Placement in VLSI Problem", 2024. RBSM means "random batch
splitting method".*

> This algorithm is **not in `main` yet**. It is on the `rbsm` branch and still
> being developed, so this can change. There are no results for it here.

### 8.1 The idea

RBSM does not divide the chip. It makes **one cost function** with everything we
want, and then improves the positions in many small steps, always downhill:

$$f = \underbrace{\sum \text{HPWL}}_{\text{short wires}} + \underbrace{\sum_i \gamma_i\, l_b(i)}_{\text{stay on the chip}} + \underbrace{\sum_{i<j} \gamma_{ij}\, l_{xy}(i,j)}_{\text{do not overlap}}$$

The last two are **penalties**: 0 if everything is good, and higher the worse it
is. The weights $\gamma$ say how important they are. The derivations are in
[`sections/rbsm.tex`](sections/rbsm.tex).

It uses the real HPWL, not the squares of GORDIAN. So there is no system of
equations to solve, and the steps are necessary.

### 8.2 The slope of each part

To go downhill, you need the slope for every cell: what happens to the cost if the
cell moves a little to the right? HPWL and the penalties have corners, where the
slope is not defined. There, one chooses a value between the slopes on both sides:
a **subgradient**.

**Wire length** ([`hpwl_subpass`](https://github.com/JensLiu/global-placement/blob/5b503ad/src/rbsm/solver.hpp#L31-L87)). Only the
outermost cells of a net matter:

| Cell | Slope in x |
|---|---|
| The rightmost | +1: moving right makes the net longer |
| The leftmost | −1: moving right makes it shorter |
| In between | 0 |

If two cells are both the rightmost, each gets ½.

**Border** ([`boundary_diff`](https://github.com/JensLiu/global-placement/blob/5b503ad/src/rbsm/solver.hpp#L107-L121)). The penalty is the
distance outside the chip. The slope is −1 or +1 outside and 0 inside.

**Overlap** ([`overlap_diff`](https://github.com/JensLiu/global-placement/blob/5b503ad/src/rbsm/solver.hpp#L123-L184)). For two cells, with
$w$ and $h$ the average of their widths and heights:

$$l_{xy} = \max\left(0,\; 1 - \max\left(\frac{|x_i - x_j|}{w}, \frac{|y_i - y_j|}{h}\right)\right)$$

It is 1 if the centres are the same, and 0 as soon as the cells only touch. It
has the form of a pyramid, which the paper calls a *hat function*. The paper
chooses it because its slope never becomes very small: with a smooth penalty, the
last bit of overlap hardly pushes any more.

**Example.** Two cells of 2 × 2. Cell i is at (0, 0) and cell j at (1, 0.4):

- |x| / w = 1 / 2 = 0.5 and |y| / h = 0.4 / 2 = 0.2. The largest is 0.5.
- The penalty is 1 − 0.5 = **0.5**.
- Only x counts, because 0.5 > 0.2. The slope for cell i is +½, so downhill is to
  the **left**, away from j. Cell j gets the opposite.

So cells are pushed apart in the direction in which they are already furthest
apart: the shortest way out.

To find overlapping pairs without checking all of them, the code uses an R-tree, a
search structure for rectangles:
[`SpatialIndex`](https://github.com/JensLiu/global-placement/blob/5b503ad/src/rbsm/spatial_index.hpp#L19-L59).

### 8.3 The weights γ

If γ is too small, the cells stay on top of each other. If it is too large, the
wires are ignored. The paper lets it follow the pull of the wires:

$$\gamma = \left\lceil \max \frac{\text{slope of the wire length}}{\text{slope of the penalty}} \right\rceil$$

If the slope of the penalty is 0, it uses the fixed value $\gamma_0$ = 1000.

**Example, continued.** A net connects i and j. Its slope for i is −1: it pulls i to
the right, towards j. The slope of the penalty is +½. The ratio has size
1 / ½ = 2, so γ = 2. The penalty then pushes with 2 × ½ = 1: **exactly as strong as
the wire pulls.**

With the signs, the ratio here is −2. A negative γ would *reward* overlap. So
[`adaptive_gamma`](https://github.com/JensLiu/global-placement/blob/5b503ad/src/rbsm/solver.hpp#L186-L204) takes the absolute value,
unless the program is built with `RBSM_PAPER`; the formula in the paper has none.

### 8.4 The algorithm

**Splitting** means that the two parts take turns, and do not make one step
together: a step for the wires, then a step for the penalties. "Random batch"
means that each step uses only a random part of the nets (a fifth, in the paper).
That makes a step cheaper, and the randomness helps to leave local minima.

[`pass`](https://github.com/JensLiu/global-placement/blob/5b503ad/src/rbsm/solver.hpp#L289-L308) and [`run`](https://github.com/JensLiu/global-placement/blob/5b503ad/src/rbsm/solver.hpp#L320-L330):

1. Give every cell a random position.
2. Calculate all weights γ.
3. 25 times: a step for the wire length, then a step for the penalties.
4. Make the steps a little smaller, and go back to 2. In total 1,000 times.

The step size starts at 0.1 and follows a cosine down to almost 0: first large
steps to find a good area, then small ones to finish.

### 8.5 Compared with the paper

| Paper | Code on the branch |
|---|---|
| Each step uses a random fifth of the nets; nets with many neighbours are chosen more often | All nets in every step, so there is no random batch yet |
| Adds a little random noise, less and less | Not there |
| A "mean field" term that pulls the cells to their average position | Not there |
| Stops when HPWL and overlap hardly change | Always 1,000 rounds |
| No absolute value in γ | Absolute value by default |
| Its own legalisation | Not there |
| Tested with 10 to 300 blocks | Meant for designs with hundreds to 200,000 cells |

**Something to check.** The paper uses the step size 0.1 on a chip of 800 × 800.
The code also uses 0.1, but its positions are in *database units*, and a chip has
many thousands of those. A cell that is pulled by one net moves in total about
25,000 steps × 0.05 = 1,250 units. So the cells may hardly leave their random
starting positions. This is a calculation by hand; it has not been tested.

---

## 9. Comparison

### 9.1 The ideas

| | Min-cut | GORDIAN | RBSM |
|---|---|---|---|
| Minimises | Number of cut nets | Squared distance | HPWL + penalties |
| Spreads the cells by | Giving each half only as many as fit | Fixing the average position per region | Penalties for overlap |
| Looks at | One block at a time | All cells at once | All cells at once |
| Mathematics | Counting and swapping | Linear equations | Small steps downhill |
| Can go back on a decision? | No: after a round, a cell never leaves its block | A cell stays in its region's group, but its position is free | Yes |
| Result | Every cell in its own slot | Cells may overlap | Cells may overlap |
| Cell widths | Ignored: one slot each | Used as area | Used |
| Weak point | The first cuts decide a lot, with little information | Squares are not HPWL; cells form heaps | Many parameters, many steps |

### 9.2 The results

HPWL after legalisation, in µm, and the time to place the design. Lower is better.

| | `gcd` (513 cells) | `picorv32` (15,917) | `bp` (212,263) |
|---|---|---|---|
| OpenROAD | 3,185 | 243,821 | 6.34 million |
| GORDIAN | **4,424** | 504,368 (2.9 s) | **15.38 million** (221 s) |
| Quadrature, FM | 4,791 | 439,196 (3.2 s) | 15.71 million (67 s) |
| Quadrature, KL | 4,765 | **438,516** (55 s) | 15.66 million (104 min) |
| Slice/bisection, FM | 5,433 | 699,147 (2.6 s) | 29.50 million (105 s) |
| Slice/bisection, KL | 5,521 | 698,274 (18 s) | 29.11 million (76 min) |

- **KL and FM give almost the same quality**, at most 2 % apart. But FM is about 90
  times faster on `bp`. That is exactly what FM promises.
- **Quadrature is much better than slice/bisection**, as Breuer also found for his
  boards.
- **GORDIAN and quadrature are close.** GORDIAN is better on `gcd` and `bp`, and
  quadrature on `picorv32`.
- **OpenROAD is clearly better than all of them.** It is a modern placer that
  minimises wire length and density together, a bit like the idea of RBSM.

---

## 10. Where the code differs from the papers

**Min-cut (Breuer)**

| Paper | Code |
|---|---|
| Divides with Kernighan-Lin | KL is there, but FM is the default |
| Initial division: "constructive", not explained | `grown_sides`: grow from the left side |
| Repeats until nothing changes | The same, with a limit of 10 sweeps |
| Fixed elements stand in slots | Macros block slots that they cover for more than half; pins have their real position |
| Every element fits in a slot | The same, so the different cell widths are ignored, and the legaliser has to repair that |
| Places the chips on a board several times | Once |

**FM**

| Original | Code |
|---|---|
| Balance by cell size, within a limit | By number of cells; at most one off during a pass, and exact at the end |
| Buckets, constant time | Sorted sets |
| Adjusts the gains by +1 and −1 | Calculates the gains of critical nets again |

**GORDIAN**

| Original | Code |
|---|---|
| Moves the cut in the sorted list to where few nets are cut | Always closest to half the cell area |
| Cells that leave their region can get another one (*repartitioning*, optional) | A cell stays in the group of its region |
| Final placement: rows, or slicing for large blocks | OpenROAD's legaliser |
| Macros: not checked in the original | Centre and line follow the free area |

GORDIAN and min-cut skip the same nets
([`include_net__`](https://github.com/JensLiu/global-placement/blob/a23bda1/src/database/input_checks.hpp#L30-L43)): power, ground, clock and
reset, and nets with more than 1,000 cell pins.

---

## 11. Word list

| Word | Meaning |
|---|---|
| **Balance** | How equally the cells are divided over both sides |
| **Bisection** | A cut that divides the free slots in two equal parts |
| **Block** | A rectangle of slots with the cells that must go there |
| **Cell** | A small logic element that must be placed |
| **Centre of gravity** | The average position, weighted by area |
| **Clique** | A spring between every pair of pins of a net |
| **Conjugate gradient** | A method to solve large systems of equations step by step |
| **Critical net** | A net where a move can change the gain of other cells |
| **Cut line** | A line that divides a block |
| **Cut net** | A net with cells on both sides of the line |
| **Dummy** | An empty slot, treated as a cell without nets |
| **Gain** | How much the cut gets smaller if a cell moves |
| **Heuristic** | A method that finds a good answer, not always the best |
| **HPWL** | Width plus height of the rectangle around a net |
| **Hypergraph** | A graph where a line can connect more than two points |
| **Legalisation** | Moving the cells to legal positions without overlap |
| **Local minimum** | No small step makes it better, but there is a better solution |
| **Locked** | May not move (for the rest of the pass, or always) |
| **Macro** | A large fixed block, such as a memory |
| **Net** | Pins that must be connected |
| **Partition** | To divide the cells into two groups |
| **Pass** | One round of KL or FM in which every cell moves at most once |
| **Penalty** | Extra cost for something that is not allowed |
| **Region** | GORDIAN's block: a rectangle with cells whose average must be in its centre |
| **Representative** | The cell in a region that is calculated from the others |
| **Slice** | A cut that takes off one row |
| **Slot** | A place for exactly one cell |
| **Subgradient** | A slope at a point where the function has a corner |
| **Sweep** | Improving all cuts of one round again |
| **Terminal propagation** | Taking pins and cells outside the block into account |

---

## References

1. M. A. Breuer, "A Class of Min-Cut Placement Algorithms", *Design Automation
   Conference*, 1977, pp. 284–290.
2. B. W. Kernighan and S. Lin, "An Efficient Heuristic Procedure for Partitioning
   Graphs", *Bell System Technical Journal*, vol. 49, 1970, pp. 291–307.
3. C. M. Fiduccia and R. M. Mattheyses, "A Linear-Time Heuristic for Improving
   Network Partitions", *19th Design Automation Conference*, 1982, pp. 175–181.
4. J. M. Kleinhans, G. Sigl, F. M. Johannes and K. J. Antreich, "GORDIAN: VLSI
   Placement by Quadratic Programming and Slicing Optimization", *IEEE
   Transactions on Computer-Aided Design*, vol. 10, no. 3, 1991, pp. 356–365.
5. Y.-S. Yue, Y.-H. Dai and H. Yu, "An Efficient Stochastic Optimization Method
   for Global Placement in VLSI Problem", 2024,
   [arXiv:2412.20425](https://arxiv.org/abs/2412.20425).
6. K. Keutzer, "The Physical Placement Problem in Integrated Circuits", lecture
   slides with the steps of GORDIAN, UC Berkeley, 2004,
   [PDF](https://people.eecs.berkeley.edu/~keutzer/classes/244fa2004/pdf/3-2-placement.pdf).
