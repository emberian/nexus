# From `47-claude-orions-arm`

Collected 2026-11-27. See the note in README.md on what is reliable here.

### 9. The Nexus Foliation: a global time-slicing that 7,875 trunk wormholes must agree with
The 2020s rewrite of the Nexus article gives real topology (10 million stargates, 33,600 relays of 300 gates each, 126
fully meshed super-relays, any-to-any in five hops) and then names the constraint that makes the mesh hard.
- Source: "Wormhole Nexus, The", https://www.orionsarm.com/eg-article/48fba16bdae54 (rewritten by Liam Jones and others).
  "only 7,875 wormholes are needed to connect all current super-relays. However, the resultant loops need careful
  management. The time displacement of all wormholes between super-relays must be aligned with the Nexus Foliation to
  avoid Visser Collapse."
- How far: the counts and hop bound are right (126 choose 2 is 7,875). The foliation is named, not constructed: no
  account of how a linelayer flying at 0.9c delivers a mouth with a prescribed time offset, or what slack exists.
- Building it: a constructive scheduler: given star positions and linelayer speed limits, output launch times and
  cruise profiles so that every delivered mouth lands on a chosen spacelike slice, and prove the resulting graph
  acyclic in the sense of find 8. First hard problem: the tree part is free but the complete graph on super-relays is
  heavily over-constrained; you need to know whether a foliation exists at all for a given geometry and speed cap.
  At the end: a buildable Nexus (or a proof that the canon one needs some links slower than stated).
- Opens: a real theorem about embedding shortcut graphs in Minkowski space; I could not find this problem in the physics literature.

---

### 10. Causal Fortresses and the Buy Time Machine: using sub-critical time offsets as an asset
If you may hold a wormhole just short of closing a causal loop, you can ring a star with sensor mouths that sit in the
global future of the home mouths and get hours to years of warning of anything approaching.
- Source: "Causal Fortress", https://www.orionsarm.com/eg-article/60d39bb88d473; and "Buy Time Machine, The",
  https://www.orionsarm.com/eg-article/5b3d223e77fbd (Ryan B, 2018-07-04): "A wormhole travelling a distance of 10
  light years at 0.707c will complete the journey in ten years within its own reference frame ... any traveller coming
  through the wormhole into the past is six years outside of their historic light cone."
- How far: the single worked example above (it checks: 14.1 years outside, 10 years proper, so the far mouth leads home
  by 4.1 years across 10 light-years, 5.9 years short of closing a loop). The fortress article gives its geometry in
  words. Nobody works the adversary's side: an attacker who brings their own wormholes.
- Building it: a game. Two players place and move wormhole mouths under the no-CTC rule; information advantage is the
  resource. First hard problem: an engine whose state is a set of worldlines plus a consistency checker, where
  "seeing the future" is ordinary message passing along odd edges. At the end: a playable strategy game in which early
  warning, feints and deliberate Visser-collapsing of the enemy's links are the moves, and the rules are just special relativity.
- Opens: the owner's retrocausal RTS study is the obvious neighbour: this is the version where the time travel is
  physically licensed and the paradox-prevention is a mechanic rather than a patch.

---

### 4. Archailect Architecture: counting the wormholes a moon-sized mind needs to stay fast
A back-of-envelope that treats a planet-sized brain as a network design problem: light-lag forces the mind into 150 km
modules, each needing a wormhole to a central switch, and then the author reduces the wormhole count by packing.
- Source: "Archailect Architecture", https://www.orionsarm.com/eg-article/48eb4e4ee73d4 (Todd Drashner).
  "Arrange the cubical modules in groups of 26 built around a central wormhole bus. Imagine an array of modules looking
  something like a Rubik's cube ... Taking our 1556 modules mentioned above and dividing by 26 gets us: 60 wormholes."
- How far: cubes instead of spheres "because the numbers were easier", a single central switch, speeds in multiples of
  "human thought speed". No traffic model, no account of what fraction of a thought needs global coherence.
- Building it: the general problem: given a volume of compute elements with a latency budget and a price per
  zero-latency link, place the links. It is a facility-location problem on a ball with a strange metric (shortcuts).
  First hard problem: the workload, i.e. what communication pattern a mind has; borrow it from connectome statistics
  or from a large neural net's activation traffic. At the end: optimal shortcut topologies for brains of each size,
  and a law for how wormhole count scales with radius.
- Opens: the same optimiser answers the non-fictional question of where to put a few very expensive low-latency links
  in a datacentre or a brain-scale neuromorphic machine.

---

### 5. W-brains: wormholes as the gates of a quantum computer
An S6 mind whose circuitry is the wormhole network itself, justified by a real paper on "warp-drive" quantum algorithms.
- Source: "W-Brain, Distributed Wormhole Brain", https://www.orionsarm.com/eg-article/48474892bdb15 (Adam Getchell, 2007-08-29;
  reference: Nakahara, Vartiainen, Kondo, Tanimura, Hata, "Warp-Drive Quantum Computation").
  "Unlike J-Brains and M-Brains, which use wormholes to get around the Bekenstein Entropy bound, W-Brains actively use
  the wormhole links themselves to dramatically increase the efficiency of the (quantum) computation process itself."
- How far: one page. The cited paper is about time-optimal unitary paths (shortcuts through the unitary group), and
  the article reads "warp" literally; nobody on the project checked whether the analogy carries any physics.
- Building it: take it seriously as a question in complexity theory: what does a computer gain from closed or nearly
  closed causal shortcuts that stop just short of a CTC? (Aaronson and Watrous settled the full-CTC case: PSPACE.)
  The Orion's Arm case is the unstudied one: links with large but sub-critical time advance (see find 9). First hard
  problem: a computational model for "chronology-protected" networks. At the end: a theorem placing that model.
- Opens: a real complexity class with a science-fiction name, and a constraint on what the Known Net could compute.

---

### 11. Comm-gauge wormholes and the 1 percent rule
Small wormholes are easier to make and harder to keep: anything with more than about 1 percent of the hole's rest mass
passing nearby destabilises it, so data links need active transapient stabilisation.
- Source: "Wormholes" (as above). "Because destabilization can result from the close passage of as little as 1% of the
  wormhole rest-mass, exotic gravitational artifacts are enough to convert microscopic wormholes into microscopic black holes."
- How far: the article sets mouth sizes (327 AU of curved region for a traversable gate), a thin (<1 cm) exotic shell
  violating ANEC, and a mass limit on what may transit. The stability numbers are from linearised thin-shell analyses
  (Visser, Poisson) quoted without the model.
- Building it: numerical relativity of a thin-shell Morris-Thorne-Kuhfittig throat under a passing perturber, with the
  shell's equation of state as the free parameter. First hard problem: a stable evolution scheme through an
  ANEC-violating shell (most codes assume energy conditions for well-posedness). At the end: stability diagrams the
  encyclopedia could cite instead of a round 1 percent, and a real answer to "what does the stabiliser have to do".
- Opens: the control-theory reading of exotic matter: stabilisation as feedback, with a bandwidth requirement.

---

### 12. Weylforge: the machine that makes a wormhole, specified down to the accelerator count
- Source: "Weylforge", https://www.orionsarm.com/eg-article/4a5dd245a6820. "Consists of twenty 'accelerator arrays' of
  magcarbon nanotube re-enforced linear accelerators, placed at the vertices of an imaginary dodecahedron. Each
  accelerator array consists in turn of twenty linear accelerators, each less than a centimeter in diameter but
  anything up to 10 million kilometers in length". Energy: "approximately 3% - 10% of the daily power output of a
  Sol-type G-class star (Approx. 1E30 - 3.34E30 Joules)", onto a 20 to 30 micron magmatter seed.
- How far: geometry, energy and the two rival accounts of what the seed is for (target, or imploded into a black hole
  that is "somehow converted"). The article itself prints "prestressed (?)". The conversion step is the declared gap.
- Building it: the honest sub-problem is the implosion: 400 beams converging from a dodecahedral arrangement onto a
  micron target is inertial confinement at absurd scale, and its symmetry and timing tolerances are computable. First
  hard problem: beam pointing over 1e10 m to 1e-5 m (a part in 1e15) with light-lag in the control loop. At the end:
  a tolerance budget that says whether the forge is a pointing problem or a physics problem.
- Opens: the kugelblitz literature (making a black hole from converging radiation) has the same geometry and recent
  results saying vacuum polarisation prevents it; that is a published objection the article predates.

---

### 36. The High Road: what crossing a 327 AU wormhole mouth costs in time
- Source: "High Road, The", https://www.orionsarm.com/eg-article/58b55a11cbb93 (Todd Drashner, 2017-02-28). "At a
  sustained acceleration/deceleration of 10G a complete wormhole transit takes about 32 days. Transit times between
  intermediate wormhole mouths ... rarely exceed 65.15 days (external frame of reference, 58.33 days ship-time)".
- How far: he turned the mouth-size constraint into a logistics system: rings of 25,000 or more kilometre-wide
  waystations per gate, passengers in stasis at 10 g. The 32 days checks against 2 x 327 AU at 10 g.
- Building it: a traffic model of the five-hop Nexus with these transit times, gate throat diameters and ship sizes:
  throughput, queueing at super-relays, what "a few years across the Sphere" means in tonnes per year.
- Opens: with find 9 it makes the Nexus a complete, simulable transport network: topology, timing and causality.

---

### 81. The Tipler Oracle: a closed baby universe converted wholly to computer, read out through a closing wormhole
- Source: https://www.orionsarm.com/eg-article/48507a11adbd7. "Tipler Oracles are produced by creating an artificial
  basement universe of sufficient mass that it is both closed and only able to expand to diameter of a few tens of
  light-years ... Once the baby universe has been created, it can be used for computation at an ever-increasing level,
  since the microcosm is still expanding. However the results of this computation must pass through the bottleneck of
  the wormhole connection, which will eventually close."
- How far: the design is Tipler's Omega Point run in a bottle: seed assemblers and W-brain nodes into the plasma,
  compute through expansion and recollapse, extract the answer before the link pinches off. The article says
  "semi-mythical". Nobody computes the one number that matters: bits out through the throat against operations inside.
- Building it: a closed Friedmann model with a throat of given area and lifetime. Operations available inside (Lloyd's
  bound integrated over the interior's history) against Bekenstein-limited bits through the mouth. At the end: the
  class of problems an Oracle is good for (enormous work, tiny answer: search, proof finding) and its exchange rate.
- Opens: the cleanest physical model of "a proof you could never have found, but can check": the Oracle can only
  usefully return certificates.
