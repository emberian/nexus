# nexus

Which wormhole networks can exist without building a time machine, and the game you get when they almost do.

Give each wormhole mouth a clock and move the mouths about: a network of them can close a path into its own past. Orion's Arm has two answers that cannot both hold (a 2005 rule that only acyclic graphs are safe, and a current article with a full mesh of 126 relays). The mathematics is special relativity plus a constraint on a graph. The game is the same thing played: fleets, slow light, and mouths kept just short of critical, where a warning from the global future is a move.

## What holds

A network of moving wormhole mouths has a closed timelike path if and only if some simple cycle of mouths has a proper time $\tau$ whose earliest light-cone return map comes back strictly before $\tau$ ($F_C(\tau) < \tau$), with a chronology horizon at the boundary $F_C(\tau) = \tau$. When every mouth sits at rest in one frame, shifts add around cycles: chronology holds if and only if every directed cycle has positive weight $\sum (d_e - \Delta t_e) > 0$ (or zero sum with positive ambient turnaround), which by Farkas' lemma is equivalent to a global spacelike time function (*Nexus foliation*) whose mouth offsets come from a potential varying strictly slower than light ($|\psi(u) - \psi(v)| < \|x_u - x_v\|$).

Neither Orion's Arm rule holds as stated, and they fail in opposite directions:

- **Getchell (2005/2006) is neither necessary nor sufficient.** Any mesh whose clock offsets come from a subluminal potential $\psi$ is chronology-safe regardless of how many cycles it has. Conversely, even an outward-grown tree with zero backtracking closes a two-wormhole time loop when one relayed mouth coasts faster than another, or at a single speed ($0.70c$) when two legs leave a relay in different directions.
- **The 2026 *Wormhole Nexus* $K_{126}$ mesh ($7,875$ wormholes) works by interior-forge outward delivery, and its real bottleneck is frame agreement across a moving galaxy.** Carrying one mouth from a stationary origin relay across an ideal $10,000\text{ ly}$ 36-gon outer ring hits a $57,804\text{ yr}$ antipodal sign-change floor ($129,862\text{ yr}$ under straight cruises capped at $0.74c$; $237\text{ Myr}$ on closely packed synthetic spurs), whereas the article's own mechanism—interior Weylforges launching pairs outward symmetrically at matching $\int (1 - \gamma^{-1})\,dt$—reaches a $5,000\text{ ly}$ ring from the center in $6,757\text{ yr}$ at $0.74c$ and completes our synthetic 126-node schedule in $7,987.8\text{ yr}$, inside the $8,332\text{ yr}$ wormhole era. The $1,382\text{ AU}$ spacing ($1,368\text{ AU}$ unrounded) stops $70\%$-mass blast cascades; a $0.1\text{ ly}$ sphere has volume ratio $767$ to one exclusion sphere, which at FCC packing density $0.7405$ fits $\sim 567$ disjoint exclusion spheres (not $768$, though still above the $425$ mouths of a super-relay). Static gravitational redshift telescopes to zero around inter-star cycles and only limits vertical separation inside one star's well.

## Where things are

- [`CHRONOLOGY.md`](CHRONOLOGY.md): the exact moving-worldline and stationary chronology theorems, the Nexus foliation duality, data structures and numerical failure modes, and line-by-line primary-source checks of Getchell (2005/2006), Visser (1992/1993, 1997), and the 2026 Orion's Arm articles.
- [`proofs/Chronology.lean`](proofs/Chronology.lean): `Init`-only Lean 4 file proving polymorphic simple-cycle reduction on moving worldlines, discrete `Int` monotone interval pruning, `Int`-metric McShane–Whitney interpolation and a telescoping-sum cycle inequality, plus precomputed integer arithmetic instances for Getchell's trees and the $\beta = 4/5$ boosted wormhole.
- [`src/`](src/): Rust implementation (`f64`, not yet linked to Lean):
  - [`src/spacetime.rs`](src/spacetime.rs): Minkowski intervals, 3D Lorentz boosts, closed-form future/past light-cone intersections on inertial segments, and constant-proper-acceleration brachistochrones.
  - [`src/static_net.rs`](src/static_net.rs): Bellman–Ford + zero-cycle chronology check, McShane–Whitney foliation potentials, and Visser + $1,368\text{ AU}$ blast-cascade simulation.
  - [`src/worldline_net.rs`](src/worldline_net.rs): piecewise-inertial moving-mouth return maps, monotone interval pruning, and bounded simple-cycle search.
  - [`src/nexus_canon.rs`](src/nexus_canon.rs): 126-relay ($K_{126}$, $7,875$ wormholes) model on synthetic hexagonal coordinates, one-sided vs. bilateral linelayer schedules, FCC packing check, and Roman-ring *Buy Time Machine* bounds.
  - [`src/game.rs`](src/game.rs) & [`src/bin/nexus.rs`](src/bin/nexus.rs): solo tactical prototype (*Causal Fortress*) where visibility and move legality use only the local past light cone $J^-_{\mathcal{N}}(p)$, and cycles resolve at the first horizon by pinching the least-stable throat ($\Lambda = \sigma \mu$) and propagating its blast shell at $c$.
- [`web/index.html`](web/index.html): standalone HTML/JS Minkowski diagram and 1+1D *Causal Fortress* sketch (`open web/index.html` locally; separate JS physics loop, not compiled from `src/`).
- [`HORSESHIT.md`](HORSESHIT.md): blunt audit of what here is still duplicated in JS, `f64`-approximate, frame-broken on boosted cascades, capped at 6-hop DFS, or unbuilt.
- [`START.md`](START.md): the first hard problem.
- [`sources/`](sources/): the finds this came from, as collected on 2026-11-27 in [nextember](https://github.com/emberian/nextember). Quoted posts are primary; the commentary around them is not.
- [`TERMINAL.md`](TERMINAL.md): how to start a working session here.

## Companion repositories

Three pieces of this problem connect directly to work in sister repositories:

- **[`obend`](https://github.com/emberian/obend):** Continuous-thrust Rindler or orbital mouth worldlines and continuous chronology-horizon barriers ($F_C(\tau) - \tau > 0$ across a trajectory tube) are the Lorentzian counterpart of `Obend.Analysis.Flowpipe`'s validated Picard–Lie interval ODE enclosures (`verifyTrajectorySafety`). Exporting a proved rational foliation and witness checker from Lean over C FFI (`@[export]`) also closes the current split between `proofs/Chronology.lean` and `src/`.
- **[`dregg`](https://github.com/emberian/dregg):** Each vessel or relay along its proper time $\tau$ is a linear cell in a causal partial order $(M/\!\sim, \preceq)$ where issuing two incompatible burns from one $\tau_0$ into spacelike-separated cones is turn equivocation.
- **[`minidregg`](https://github.com/emberian/minidregg):** Hosting a match inside a sandboxed `grain-runtime` process lets `observe(p)` return only $J^-_{\mathcal{N}}(p)$ over the wire, so spacelike-hidden enemy linelayers never sit in a player's browser memory waiting to be read. And `World.admit` laws with constructive refusals (`can --any`) fit the wormhole exchange in [`sources/14-astra-sf.md`](sources/14-astra-sf.md): a proposed link $(u, v, \Delta t)$ that breaks the Nexus foliation is refused naming the violated cycle $C$ together with the admissible offset window $(\Delta t_{\min}, \Delta t_{\max})$.

## Running

```sh
lean proofs/Chronology.lean
cargo test --lib -- ''
cargo run -- summary     # Canon K_126 audit + relativistic tactical scenarios
cargo run -- play        # Interactive Causal Fortress CLI command session
```
