# nexus

Which wormhole networks can exist without building a time machine, and the game you get when they almost do.

Give each wormhole mouth a clock and move the mouths about: a network of them can close a path into its own past. Orion's Arm has two answers that cannot both hold (a 2005 rule that only acyclic graphs are safe, and a current article with a full mesh of 126 relays). The mathematics is special relativity plus a constraint on a graph. The game is the same thing played: fleets, slow light, and mouths kept just short of critical, where a warning from the global future is a move.

## Where things are

- [`CHRONOLOGY.md`](CHRONOLOGY.md): exact closed timelike path, null-horizon, simple-cycle reduction, and spacelike foliation (*Nexus Foliation*) theorems for moving-mouth worldlines and stationary networks; data structures, complexities, and numerical/physical failure modes; and primary-source audits of Getchell (2005/2006), Visser (1992/1993, 1997), and the 2026 *Wormhole Nexus* / *Buy Time Machine* / *Causal Fortress* / *High Road* / *Linelayer* canon.
- [`proofs/Chronology.lean`](proofs/Chronology.lean): standalone Lean 4 core (`Init` only, zero external dependencies) proofs of universal simple-cycle reduction on arbitrary moving worldlines, monotone interval pruning, McShane–Whitney Lipschitz interpolation and foliation soundness, outward-tree counterexamples to Getchell's rules, and the boosted comoving-wormhole snapshot paradox.
- [`src/`](src/): zero-dependency Rust chronology, foliation, and relativistic strategy engine:
  - [`src/spacetime.rs`](src/spacetime.rs): cancellation-free Minkowski intervals, 3D Lorentz boosts, closed-form future/past light-cone intersections, and relativistic brachistochrones.
  - [`src/static_net.rs`](src/static_net.rs): Bellman–Ford + tight-subgraph zero-cycle chronology checker, McShane–Whitney foliation synthesizer and independent verifier, and Visser + $1,368\text{ AU}$ cascade collapse simulator.
  - [`src/worldline_net.rs`](src/worldline_net.rs): piecewise-inertial moving-mouth chronology scanner with certified monotone interval pruning.
  - [`src/nexus_canon.rs`](src/nexus_canon.rs): 126-super-relay ($K_{126}$, $7,875$ trunk wormholes) hexagonal Nexus model, one-sided vs. bilateral deployment scheduler, sphere-packing and gravitational stratification checks, and Roman-ring Buy Time Machine bounds.
  - [`src/game.rs`](src/game.rs) & [`src/bin/nexus.rs`](src/bin/nexus.rs): playable covariant relativistic strategy engine (*Causal Fortress*) with strict quotient past-light-cone visibility $J^-_{\mathcal{N}}(p)$, local move legality, Visser weakest-throat collapse, light-speed energetic cascades, and Lorentz-boosted frame replay.
- [`web/index.html`](web/index.html): self-contained interactive Minkowski spacetime diagram and playable *Causal Fortress* command deck (`open web/index.html` locally).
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
