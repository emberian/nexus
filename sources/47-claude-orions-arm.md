# From `47-claude-orions-arm`

Collected 2026-11-27. See the note in README.md on what is reliable here.

### 8. Chronology protection as a network management problem: Visser collapse and Roman rings
The setting allows wormholes and forbids time machines by a mechanism, not a decree: bring two mouths within their
time offset and vacuum fluctuations pile up and destroy the hole. The interesting part is multi-hole loops.
- Source: "Wormholes", https://www.orionsarm.com/eg-article/48545a0f6352a (Drashner and Getchell, with Sandberg and Inniss; 2006-03-13).
  "Of far greater concern is the possibility of a 'Roman' configuration ... a set of wormholes by themselves are not
  time machines, but form a network that does produce a time machine. If a Closed Timelike Curve starts to form, the
  Visser Effect will propagate through the wormhole network ... This will result in the collapse of the smallest or
  least stable wormhole pair in the affected network".
- How far: the single-pair condition is stated exactly (mouth separation must exceed time displacement). For networks
  they give the qualitative rule and the failure mode (weakest link dies). Which link is "least stable", and what a
  ship in transit experiences, is left out.
- Building it: a formal model: a graph of spacetime events with wormhole edges carrying (delta-x, delta-t), and the
  property "no cycle is timelike or null". Deciding it is a negative-cycle problem in a Lorentzian weight; maintaining
  it while mouths move at relativistic speed is an online version. First hard problem: the right weight semiring
  (intervals are not additive around a loop of moving mouths). At the end: a verified chronology checker and a
  traffic simulator that shows a Roman collapse propagating.
- Opens: finds 9 and 10 are both instances; also it is a clean playground for anyone who has built a causally odd game engine.

---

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

### 15. The 2005 rule against loops, and the 2020s mesh that breaks it
The project's own physics paper says how to keep a wormhole network from becoming a time machine: no cycles at all.
The current Nexus article has a complete graph on 126 nodes. Both are canon.
- Source: Adam Getchell (UC Davis), "Wormhole Engineering in Orion's Arm: An Overview", second version 2006-01-14,
  https://www.orionsarm.com/fm_store/Wormhole_Engineering_Overview.pdf. "To avoid Roman time machines in general, one
  of two criteria are sufficient: The wormhole network consists only of directed, acyclic graphs; Wormhole linelayers
  carry wormhole mouths from core systems to exterior systems only; no 'backtracking' networks allowed." And the worked
  case: "if a second linelayer is sent back to the original system, it will generate a CTC when ~ 5 ly distant. Thus,
  Chronodynamics significantly restrict wormhole placement."
- Also in it: a deployment speed cap from linear instability under Lorentz contraction ("This constrains transport
  velocities to < .74c"), and the collapse yield ("M ~ 0.30 a ... the release of about 70% of the wormhole mass as
  radiated energy"), which the Metric Bomb article's "approximately 70% of its mass as energy" matches.
- How far: Getchell gives sufficient conditions and one numeric example. The later authors need necessary-and-sufficient
  ones (a mesh is allowed if every loop's summed time shift stays below its summed light-travel distance) and wave at
  them with the word "foliation". The paper is twenty years old and cites literature "as recent as August 2005".
- Building it: reconcile them. Formalise Getchell's inequality for arbitrary cycles, prove that a network is safe
  exactly when a global time function exists that every link respects (this is the foliation), and compute how much
  slower than 0.74c each of the 7,875 trunk mouths must have been carried. First hard problem: mouths in orbit around
  moving stars drift, so the condition has to hold with margins over millennia. At the end: the theorem, the margin
  table, and an updated version of the PDF's section on networks.
- Opens: the 2005 paper deserves a second edition against the post-2005 literature (ER=EPR, Gao-Jafferis-Wall
  traversability without exotic matter, Maldacena-Milekhin "humanly traversable" wormholes). Nobody on the project has done it.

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

### 61. The FTL FAQ: an ansible is a time machine, with the construction
- Source: "FTL in OA", https://www.orionsarm.com/xcms.php?r=oa-faq&topic=FTL%20in%20OA. "you cannot have FTL,
  relativity, and causality in the same universe." And the worked case with Alice, Bob and Carol: "Notice that you
  have to use the ansible twice to make a causality violation. You might think that things would be okay if your system
  only worked once in the entire history of the universe, but this won't work - in general there is no way in which to
  decide which use of the system was the first."
- How far: the standard tachyonic antitelephone argument, done carefully (the Quantum Ansible article links an essay on it by
  former contributor Richard Baker), plus the entanglement and imaginary-mass rebuttals. The preferred-frame escape is
  begun where my extract ends.
- Building it: the trilemma as a machine-checked theorem in Minkowski space, with each escape (preferred frame,
  chronology protection, consistent histories) as an explicit extra axiom and its price. It is small enough to finish.
- Opens: once formal, find 8's wormhole rule becomes a corollary instead of a separate story.
