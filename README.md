# nexus

Which wormhole networks can exist without building a time machine, and the game you get when they almost do.

Give each wormhole mouth a clock and move the mouths about: a network of them can close a path into its own past. Orion's Arm has two answers that cannot both hold (a 2005 rule that only acyclic graphs are safe, and a current article with a full mesh of 126 relays). The mathematics is special relativity plus a constraint on a graph. The game is the same thing played: fleets, slow light, and mouths kept just short of critical, where a warning from the global future is a move.

## What holds

A network of moving wormhole mouths has a closed timelike path if and only if some simple cycle of mouths has a proper time $\tau$ whose earliest light-cone return map comes back strictly before $\tau$ ($F_C(\tau) < \tau$), with a chronology horizon at the boundary $F_C(\tau) = \tau$. When every mouth sits at rest in one frame, shifts add around cycles: chronology holds if and only if every directed cycle has positive weight $\sum (d_e - \Delta t_e) > 0$ (or zero sum with positive ambient turnaround), which by Farkas' lemma is equivalent to a global spacelike time function (*Nexus foliation*) whose mouth offsets come from a potential varying strictly slower than light ($|\psi(u) - \psi(v)| < \|x_u - x_v\|$).

Neither Orion's Arm rule holds as stated, and they fail in opposite directions:

- **Getchell (2005/2006) is neither necessary nor sufficient.** Any mesh whose clock offsets come from a subluminal potential $\psi$ is chronology-safe regardless of how many cycles it has. Conversely, even an outward-grown tree with zero backtracking closes a two-wormhole time loop when one relayed mouth coasts faster than another, or at a single speed ($0.70c$) when two legs leave a relay in different directions.
- **The 2026 *Wormhole Nexus* $K_{126}$ mesh ($7,875$ wormholes) is topologically viable, not by its stated delivery history.** Carrying a mouth outward from an existing relay at $0.74c$ gives every link $+0.442\text{ yr/ly}$ of clock lag; on a $12,000\text{ ly}$ sphere, any chord aimed back toward an older relay flips the sign unless its flight takes $57,804\text{ yr}$. Forging both mouths together and towing them outward symmetrically at matching $\int (1 - \gamma^{-1})\,dt$ sets $\Delta t = 0$ on arrival and builds the full $K_{126}$ mesh from a central forge in $\sim 6,757\text{ yr}$ at $0.74c$ (or faster from midpoint forges), inside the $8,332\text{ yr}$ wormhole era. The article's $1,382\text{ AU}$ spacing ($1,368\text{ AU}$ unrounded) stops $70\%$-mass blast cascades across a $768$-mouth cluster, while static gravitational redshift telescopes to zero around inter-star cycles and only limits vertical separation inside one star's well.

## Where things are

- [`CHRONOLOGY.md`](CHRONOLOGY.md): the exact moving-worldline and stationary chronology theorems, the Nexus foliation duality, data structures and numerical failure modes, and line-by-line primary-source checks of Getchell (2005/2006), Visser (1992/1993, 1997), and the 2026 Orion's Arm articles.
- [`proofs/Chronology.lean`](proofs/Chronology.lean): Lean 4 (`Init` only) proofs of simple-cycle reduction on arbitrary moving worldlines, monotone interval pruning, McShane–Whitney Lipschitz extension and foliation soundness, the outward-tree counterexamples to Getchell, and the boosted comoving-wormhole snapshot paradox.
- [`src/`](src/): Rust implementation (`f64`, zero external crates; not linked to Lean):
  - [`src/spacetime.rs`](src/spacetime.rs): Minkowski intervals, 3D Lorentz boosts, closed-form future/past light-cone intersections on inertial segments, and constant-proper-acceleration brachistochrones.
  - [`src/static_net.rs`](src/static_net.rs): Bellman–Ford + zero-cycle chronology check, McShane–Whitney foliation potentials, and Visser + $1,368\text{ AU}$ blast-cascade simulation.
  - [`src/worldline_net.rs`](src/worldline_net.rs): piecewise-inertial moving-mouth return maps, monotone interval pruning, and bounded simple-cycle search.
  - [`src/nexus_canon.rs`](src/nexus_canon.rs): 126-relay ($K_{126}$, $7,875$ wormholes) model on synthetic hexagonal coordinates, one-sided vs. bilateral linelayer schedules, FCC packing check, and Roman-ring *Buy Time Machine* bounds.
  - [`src/game.rs`](src/game.rs) & [`src/bin/nexus.rs`](src/bin/nexus.rs): solo tactical prototype (*Causal Fortress*) where visibility and move legality use only the local past light cone $J^-_{\mathcal{N}}(p)$, and cycles resolve at the first horizon by pinching the least-stable throat ($\Lambda = \sigma \mu$) and propagating its blast shell at $c$.
- [`web/index.html`](web/index.html): standalone HTML/JS Minkowski diagram and 1+1D *Causal Fortress* sketch (`open web/index.html` locally; separate JS physics loop, not compiled from `src/`).
- [`START.md`](START.md): the first hard problem.
- [`sources/`](sources/): the finds this came from, as collected on 2026-11-27 in [nextember](https://github.com/emberian/nextember). Quoted posts are primary; the commentary around them is not.
- [`TERMINAL.md`](TERMINAL.md): how to start a working session here.

## Running

```sh
lean proofs/Chronology.lean
cargo test --lib -- ''
cargo run -- summary     # Canon K_126 audit + relativistic tactical scenarios
cargo run -- play        # Interactive Causal Fortress CLI command session
```
