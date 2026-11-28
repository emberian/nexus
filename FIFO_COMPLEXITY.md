# FIFO complexity of moving wormhole networks

A point-to-point arrival profile on a line can have
$n^{\Omega(\log n)}$ genuine path switches, even for disjoint mouths,
reciprocal clock-preserving throats, and rational piecewise-inertial data.
Nevertheless one can find the least slack and first nonpositive return
of bounded length in a compact departure interval in polynomial time.
The bit-complexity statement uses rational null-coordinate data. In higher
dimensions even a single inertial flyby can graze the chronology boundary
strictly inside a segment.

## 1. What an edge weighs

Use units $c=1$. The state immediately before taking directed throat $i$
has the proper clock of its entry mouth. A transition $i\to j$ has weight

$$
g_{ij}(t)=T_{\mathrm{src}(j)}(\gamma_{\mathrm{dst}(i)}(t+\delta_i)).
$$

A constant transit time can be included in $\delta_i$. An arc consumes
one throat traversal. For a reciprocal matching omit transitions to the
immediate zero-delay inverse, including at the closing seam. Write $V$ for
the number of states, $m$ for the number of allowed transitions (at most
$V^2$), and $M$ for the number of mouths. These choices matter when counting
relaxations on a dense physical network.

If $p\preceq q$, every receiver event in the causal future of $q$ also lies
in the causal future of $p$. Its first proper arrival therefore satisfies
$T(p)\le T(q)$. Restricted to a timelike emitter this is FIFO, and the
inequality is strict on complete uniformly subluminal lines. Equality can
hold for different events on a common null generator. Along a path the
argument passed to the next transition is the arrival from the preceding
one. The alternative to taking a path is taking the earliest of two paths.
Thus the operations are composition and pointwise minimum.

More precisely take nondecreasing maps of the ordered extended clock
$\mathbb R\cup\{+\infty\}$ into itself fixing $+\infty$. Pointwise minimum
is associative, commutative and idempotent. Its identity is the constant
$+\infty$ map, which absorbs composition on either side. Composition is
associative with the identity clock as unit. Right distributivity is
pointwise evaluation. Left distributivity follows from
$f(\min(x,y))=\min(f(x),f(y))$. These prove the semiring laws, with
$g\circ f$ meaning first $f$, then $g$. Positive-slope continuous
piecewise-affine bijections plus the unreachable map form a subsemiring.
Different mouth clocks give typed source and destination copies of this
algebra. Ordinary partial-function composition alone can lose a route
that arrives before a gate opens. For a closed window, wait up to its
opening and use $+\infty$ after its deadline. Such maps belong to the
larger semiring and can have flat pieces and upward jumps. Open operating
endpoints require attainable/open cut information. [Chronology model, Lemma 1 and Theorems 1–2](CHRONOLOGY.md)

## 2. Theorem A. Explicit profiles on a line

Set $u=t-x$, $v=t+x$, $\eta=\operatorname{artanh}\beta$, and
$d=\exp\eta$. On an inertial segment, $\dot t=\gamma$ and
$\dot x=\gamma\beta$, so

$$
\dot u=\gamma(1-\beta)=1/d,\qquad
\dot v=\gamma(1+\beta)=d,\qquad
d=\sqrt{(1+\beta)/(1-\beta)}.
$$

Both charts have increasing piecewise-affine inverses on complete
piecewise-inertial mouths with finitely many segments. They can also
extend finite segments for computing raw arrivals before lifetime clipping.
For emission at $i(\sigma)$, reception at $j(r)$ requires **both**
$u_j(r)\ge u_i(\sigma)$ and $v_j(r)\ge v_i(\sigma)$. Hence

$$
T_{i\to j}=\max\{u_j^{-1}\circ u_i,\ v_j^{-1}\circ v_i\}.
$$

For a rightward ray $u$ is constant and the active slope is $d_j/d_i$.
For a leftward ray it is $d_i/d_j$. Taking the maximum handles even a
change of ordering at a mouth crossing. Each chart composition has kinks
only at an emitter kink or a preimage of a receiver kink. Between the union
of those cuts two lines cross at most once. A raw hop therefore has
$O(S_i+S_j)$ pieces for segment counts $S_i,S_j$. A clock translation
shifts the cuts and preserves slopes.

**Restricted slopes.** If every segment has $\eta_i=h_i\eta_0$ for
integers $h_i$, choose $\alpha=\exp(|\eta_0|)>1$ and let
$B=\max|h_i-h_j|$ across relevant segment pairs. Each positive slope is
$\alpha^q$ with $|q|\le B$. A path of at most $h$ arcs has at most
$2Bh+1$ possible positive slopes across this entire class of paths.
The all-rest case has only slope one. For a DAG, or a network with total
maps in which every reachable closed walk returns no earlier than its
departure, an earliest point-to-point path may be taken simple. Indeed,
delete a repeated-vertex excursion and propagate the earlier label by FIFO.
For fixed source $s$, an edge kink $b$ projects through the earliest
prefix clock at its tail. With total strictly increasing maps this has
at most one preimage. Between successive projected cuts, the earliest
prefix at each vertex sees just one affine formula on each outgoing edge.
Equivalently one can replace all edge formulas by these affines on
optimal prefixes. For a DAG use induction in topological order. In the
cycle-safe case the earliest labels are realized by simple paths, all
replacement inequalities hold at the optimal labels, and tracing an
optimal path gives equality. The envelope is then a minimum of affines
and is concave. Its slopes decrease at successive kinks. With $n$
vertices and $K$ total edge pieces this gives
$O((1+Bn)(K+1))$ pieces, the restricted-slope bound of §5.1.
If a hop budget is active, use a separate prefix for each layer as in
§3, giving $O((1+Bh)(1+hK))$ instead. For these statements counts are
in the represented graph. A succinct binary exponent can make $B$ large.
For explicitly given rational velocities in the lattice, divide the
indices by their gcd. Bézout then gives $r=\exp(2|\eta_0|)\in\mathbb Q$
from integer powers of the input $(1+\beta_i)/(1-\beta_i)$, with the
generator normalized accordingly. If $r=p/q>1$ in lowest terms, one
component of the reduced input ratio contains $p^{|h_i|}$. Thus $B$ is
polynomial in the expanded velocity bit length. [Foschini, Hershberger and Suri, §§2, 4, 5.1](https://sites.cs.ucsb.edu/~suri/psdir/soda11.pdf)

### A physical lower bound including every ambient shortcut

Take the hard layered affine FIFO graph of FHS Theorem 3.5 on a compact
source interval, with at most $n$ vertices and edge clocks $s_e t+b_e$.
One may take $s_e>0$ by shrinking the positive delay scaling in their
reduction. Rational coefficients suffice even starting with real
coefficients. Around each strict kink choose three rational sample times
in a small disjoint interval witnessing strict concavity (the middle
value strictly above its interpolated chord). There are finitely many
paths in the DAG. Their affine compositions and hence their pointwise
minimum at every sample depend continuously on the coefficients.
Sufficiently close positive rational coefficients preserve **every**
strict inequality and force a distinct kink in each interval. This
argument gives a combinatorial lower bound in the number of mouths.
It does not require an efficient algorithm listing the hard profile's
pieces. [FHS, Theorem 3.5](https://epubs.siam.org/doi/10.1137/1.9781611973082.27)

A separate physical construction is needed to enforce incidence and
prevent reverse and ambient shortcuts. Give each graph vertex its own
spatial cluster centered at $X_v$. For a cluster centered at $X$ write
$z=t-(x-X)$. It is nondecreasing along ambient causal legs within the
cluster and constant along a rightward null leg. Use stationary
observers at the source and destination centers with $z=\tau$.
For each graph edge $e=(u,v)$ construct four distinct mouths.

1. In cluster $u$ put a stationary departure pad at $x=X_u+a_e$ with
   $t=\sigma+a_e$, where the $a_e$ are distinct and positive.
2. Give $e$ a private cluster centered at $Y_e$. Its left mouth $L$ has
   $(t,x)=(\sigma,Y_e)$, and its right mouth $R$ has
   $(t,x)=(\sigma+C,Y_e+C)$. Both have $z=\sigma$.
3. In cluster $v$ put a receiving mouth $Q_e$ with
   $(t,x)=(b_e-R_e+\gamma_e\sigma, X_v-R_e+\gamma_e\beta_e\sigma)$
   on the proper-time range used by graph prefixes. Set
   $\beta_e=(1-s_e^2)/(1+s_e^2)$ and $\gamma_e=(s_e+1/s_e)/2$.
   Then $\gamma_e(1-\beta_e)=s_e$ and $z=s_e\sigma+b_e$.
   The finite DAG has finitely many compact prefix images from the query
   window. Enclose them in rational intervals. Continue $Q_e$ by rest
   rays on either side, preserving position and time at each join.
4. Pair the departure pad with $L$, and $R$ with $Q_e$, using reciprocal
   identity maps on proper time. Choose distinct $R_e$ large enough that
   the movement strips in each receiving cluster are disjoint and lie
   left of the observer and all departure pads. This can be done before
   choosing $C$ or spacing the clusters.

The intended null leg $L\to R$ keeps the input clock unchanged. The
rightward null leg from $Q_e$ to the next pad or final observer delivers
exactly $s_e\sigma+b_e$. This realizes every prescribed positive rational
slope with rational subluminal velocities, including the direction of its
active ray. Arbitrary independent slope assignments on a fixed set of
shared inertial mouths would not follow from this one-edge calculation.

To bound **all** competing routes, let $D$ bound the decrease of $z$ on
any throat in either direction. On the moving segment $z-\sigma$ is
bounded and on the rest tails it is constant. All other ports have
$z=\sigma$. Thus $D$ is independent of $C$ and the cluster spacing.
An ambient $R\to L$ leg costs at least $2C$ in $z$. Space the clusters so
far apart that every ambient leg between different clusters also costs
at least $2C$. Indeed its increment is at least the center separation
minus twice the sum of the two strip radii. Call either of these legs
expensive. Consecutive inverse throats separated only by a wait can be
erased by waiting the same proper duration at the original mouth.

In a reduced route, between expensive legs each complete private gadget
is traversed forward. Entering at $L$ forces departure via $R$ and entering
at $R$ cannot make progress without returning via $L$. A run therefore
projects to a directed walk in the DAG, with at most two incomplete end
gadgets. It contains at most $P=2n+4$ throat traversals. A route with
$j\ge1$ expensive legs has elapsed $z$ at least
$2Cj-(j+1)PD$. Choose $2C>2PD+\max(0,U)+1$ before spacing the clusters,
where $U$ bounds the intended elapsed time on the query. Every such route
loses. With zero expensive legs a source–destination route follows the
DAG. FIFO makes added waits harmless, even if they carry an exit onto a
rest tail. Each earliest graph prefix uses the intended affine segment.
Hence the full physical earliest arrival equals the hard graph profile.
Observers may equivalently be paired with isolated stationary partners.
The construction uses $O(n+|E|)$ mouths and pieces, a polynomial blowup
that preserves $n^{\Omega(\log n)}$. In the corresponding simple-optimal
graph class FHS gives the matching $K n^{O(\log n)}$ upper bound.

Rank one alone does not give a bound polynomial in $n,K$ alone. In the
preceding hard DAG approximate all its positive slopes by integer powers
of the *same* rational $\alpha=1+1/N$. Rounding $\log s_e/\log\alpha$
to the nearest integer makes every multiplicative error tend to one.
The finite strict chord inequalities still hold for large $N$. The
constructed rapidities are then multiples of $\log\alpha$, including
the rest tails. The exponent range in the upper bound is essential.

## 3. Theorem B. Exact decision without constructing an arrival profile

Fix a source state, a closed compact interval $[l,r]$ of its clock and
a hop budget $H$. Each raw arc $f$ is a continuous strictly increasing
PWL bijection. A closed throat window includes both the entry lifetime
and the exit lifetime pulled back through the throat transfer. Restrict
the initial seed to the starting throat window. Later arrivals can wait.
An arc from windows $[a,b]$ to $[c,d]$ has effective map

$$
g(x)=\max(c, f(\max(x,a)))\quad
\text{for }\max(x,a)\le\min(b,f^{-1}(d)),
$$

and is unreachable otherwise. Endpoints may be infinite. Its finite
domain is an initial interval, its finite pieces are affine, and the last
finite value is attained. Include floors and deadlines in the primitive
cuts. Let $K$ bound the total number of pieces and domain cuts across
the graph and $p$ the largest number of pieces of one arc.

**Forward probe.** Initialize $D_0(s)=t$ and all other labels to
$+\infty$. Set
$$D_{j+1}(v)=\min\bigl(D_j(v),\min_{e=(u,v)}g_e(D_j(u))\bigr).$$
Induction using FIFO gives the earliest arrival with at most $j+1$
traversals. For the answer minimize only over actual last arcs and depths
$0\le j<H$. The zero-hop seed would otherwise manufacture a null return.
One probe costs $O(H(m+V))$ arc/label operations, or
$O(H(m+V)\log(2+p))$ rational operations with binary-search lookup.
Two label arrays suffice. Recording predecessors for a witness costs
$O(HV)$ space. Layer order settles each copy of a state once, even if
a throat shifts its clock backward. Ordinary Dijkstra on unlayered
proper-clock readings lacks this justification.

**Reverse probe.** For a primitive input cut $b$ at state $u$, start
with deadline $b$ at $u$ and unreachable elsewhere. Invert each arc
in the order-theoretic sense
$$g_e^\leftarrow(y)=\max\{x:g_e(x)\le y\}.$$
An empty set is unreachable. A finite deadline yields a finite latest
time when reachable. The inverse uses the positive raw slope, the
feasibility of the opening, and the closed upper cutoff. Maximizing the
latest labels on reversed arcs, with the carry from the preceding layer,
computes $L_j(s;u,b)=\max\{t:D_j(u;t)\le b\}$ for every $j<H$ in a
single reverse run. This follows by taking the union of the initial
intervals of feasible departures over possible last arcs. Record these
values inside the query and its two endpoints. There are at most
$HK+2$ candidate times per source. A signed loop can project one raw
kink many times. For example iterating $f(t)=t-1$ for $t\le0$ and
$f(t)=t/2-1$ otherwise projects its sole kink to $0,2,6,\ldots$.
Using only one preimage per original edge in a budgeted problem would
miss cuts. [FHS, Lemma 4.1 and §§5.3–5.4](https://sites.cs.ucsb.edu/~suri/psdir/soda11.pdf)

**Minimum and first contact.** Take an open interval between consecutive
recorded times. At every layer the prefix label stays on one side of
each cutoff, with equality included on the left side. On a plateau at
an ordinary kink the two adjacent formulas agree. Thus by induction
in layer order, every finite label there is a minimum of affine functions.
Applying a fixed affine of nonnegative slope preserves this form,
and so do taking minima and carrying a label. A deadline may delete
an arc throughout a cell. All the finite labels, including nonempty
return $A$, are consequently concave there. Subtracting $t$ preserves
concavity. Closed deadlines and waiting floors give lower-semicontinuous
labels (at expiration a path still exists at the cut). Each attained
endpoint value is therefore at most the limit from the cell. A finite
minimum of $A(t)-t$ is attained at a candidate. Failure is monotone in
the seed once every return has expired.

Compute the forward return at every candidate. This gives both the
minimum and whether a nonpositive return exists. For the first such
endpoint whose predecessor has positive slack, positivity is an initial
interval of their common cell by concavity. Finite labels are continuous
inside the cell and left-continuous at its right endpoint. Its first
zero can be isolated by rational bisection and recovered exactly.
If the first endpoint is already nonpositive it is the answer. A
minimization corner can move the first zero away from a primitive cut.

Here are bit bounds for this last step and for strict timelike closure.
On a fixed walk of length $k\le H$ and a fixed choice of its raw affine
pieces, use entry variables $t_0,\ldots,t_{k-1}$ and $t_k=t_0$.
Add the window, query and piece inequalities and
$$t_{i+1}\ge a_i t_i+b_i+\epsilon,\qquad 0\le\epsilon\le1.$$
With $\epsilon=0$ this describes closed causal walks with waits.
A strictly timelike itinerary has some common $\epsilon>0$ since there
are finitely many legs and the raw null hits are strictly earlier.
Fixed $t_0$ bounds all subsequent times from below by forwarding and from
above by inverting from $t_k$ because all raw slopes are positive. A
bounded query does the same. Thus a nonempty cell has an optimizing
vertex for least departure or greatest margin. On boundaries choose
either adjacent closed piece.

Let $b$ bound the numerator and denominator bit lengths of every raw
affine coefficient, knot and bound. Clear denominators row by row.
There are at most a constant number of rational entries per row.
The cyclic case $k=1$ combines two coefficients in the same column.
Hadamard's inequality and Cramer's rule bound every vertex numerator
and denominator in absolute value by $D=2^{O((H+2)(b+\log(H+2)))}$.
This bound is uniform over walks and choices of pieces. Distinct candidate
rational zeros of denominator at most $D$ differ by at least $1/D^2$.
Once the bracket is narrower, its rational of least denominator recovers
the zero. Computing a continued fraction uses polynomial bit time. The
number of additional probes is polynomial in $H,b$ and the query bit
length. The same bound ensures that every positive optimum for the margin
is at least $1/D$. Adding $1/D$ to each raw arrival *before* applying the
windows and solving the weak decision problem therefore decides whether
every ambient leg can be timelike. One need never enumerate the walks
or solve their individual linear programs.

This strictness distinction matters even with nondegenerate closed
windows. Put stationary mouths at $0,100,101,1$. Open $0\to100$ with
offset $-10$ on $[10,11]$, and $101\to1$ with offset zero on $[0,1]$.
The first gate taken at 10 exits at 0 in coordinate time. The second
must be entered at 1, on the very last null ray it can receive. The
return reaches position 0 at time 2 and can re-enter the first gate at
10. Even the window-clamped slack can be negative. Change the second
gate to $101\to200$ and add the eternal gate $201\to1$ with offset zero.
Starting at the latter at 9 gives successive entry times 10 and 1, then
a return to 201 at 2, of slack $-7$. The only transition whose raw slack
is negative goes from the first gate to the second, and that transition
can only be null. Hence there is no all-legs-timelike itinerary.

Forming all cuts and evaluating the minimum for one seed state costs
$O((K+HK+1)H(m+V)\log(2+p))$ rational operations plus sorting/deduplicating
the cuts. Multiply by $V$ for all starting states. Along a forward or
reverse walk each label is produced by at most $H$ affine operations with
input coefficients (or their inverses) and selections. Using integer
homogeneous coordinates shows that bit lengths increase additively with
each matrix multiplication by an input affine matrix. This gives
polynomial bit cost, including candidate comparisons, for rational chart
data. No graph-prefix envelope is stored.

**Quantifiers.** For global strict chronology [Theorem 2](CHRONOLOGY.md)
permits $H=M$ by cutting a shortest violating itinerary at repeated
entry mouths. For a nonconstant causal loop in a disjoint reciprocal
matching, the same comparison of two entry times retains a causally
closed subarc. If necessary trim inverse throats at the new cyclic seam
and absorb their nonnegative waits. A nonempty internally reduced word
cannot disappear under cyclic reduction. Distinct mouth sites give
nontriviality of the reduced null itinerary. For a generic graph the
physical claim requires that states, inverse identifications and the
chosen hop bound actually model the allowed cycles. The solver also
bounds $H$ by the number of throat states for the physical constructor.
For an all-time rational decision add a variable $R\ge |t_i|$, optimize
the capped margin and then minimize $R$. A finite vertex exists since
a nonempty fixed-$R$ slice is bounded and polyhedral. Cramer's numerator
bound now encloses *some* feasible witness in $[-D,D]$, even with eternal
clocks. The global solver uses this box. A compact query through a
particular seed decides the return of up to $H$ hops through that window.
A distant time machine can require many laps to return to a prescribed
event. The minimum reported on a violating graph can include repeated
laps within $H$ and can differ from the minimum over simple cycles.

**Arithmetic model.** Rational $d=\exp\eta$ suffices for exact rational
charts when origins, proper break times and offsets are rational. Rational
$\beta$ alone permits $d=\sqrt3$ already at $\beta=1/2$. The geometric
and combinatorial proofs still apply over an ordered real-arithmetic
oracle. The distinction in bit complexity has an explicit reduction.
For positive integers $d_i$ keep mouth $B$ at rest until the origin event, then use
successive unit-proper-time segments of rational velocity
$(1-d_i)/(1+d_i)$. Its rightward null coordinate $u=t-x$ accumulates
$\sum_i\sqrt{d_i}$. Then park it for a proper-time unit. Mouth $A$ sits
at $x=L>0$ with its proper clock equal to coordinate time. Open the
directed throat $A\to B$ on $[L+k,L+k+1]$ with offset
$n-(L+k)$, for $n$ input integers. $B$ is left of $A$ and the whole
return has constant slack $\sum_i\sqrt{d_i}-k$. An unrestricted
polynomial bit bound would give a polynomial algorithm for the
square-root-sum comparison problem. In the special rank-one case all
Dopplers belong to one quadratic field by the argument of §2. On a
promised such input take any nonsquare velocity ratio as field
generator and test the remaining square-class ratios by integer square
roots. Arithmetic in that fixed-degree field and exact sign tests suffice
for the forward/reverse minimum queries. The rational Rust API uses the
smaller field $\mathbb Q$. [Eisenbrand, Haeberle and Singer, SoCG 2024](https://drops.dagstuhl.de/entities/document/10.4230/LIPIcs.SoCG.2024.54)

## 4. Theorem C. A transverse null tangency

In the inertial receiver's rest frame its clock differs from frame time
by a constant. The emitter event is affine in its own proper time.
Resolve the relative spatial velocity of the emitter along a unit vector
and resolve its displacement into parallel and perpendicular parts.
Writing $p$ for the magnitude of that spatial four-velocity, $q$ for
the parallel displacement at the clock origin and $b_\perp$ for the
perpendicular distance gives, including any constant throat offset,
$$
F(t)=at+c+\sqrt{(pt+q)^2+b_\perp^2},\qquad
F''(t)=\frac{p^2 b_\perp^2}{((pt+q)^2+b_\perp^2)^{3/2}}.
$$
For $p b_\perp\ne0$ this is strictly convex. For comoving mouths $p=0$
a positive separation simply contributes a constant. At $b_\perp=0$
the norm reduces to an absolute value, recovering the one-dimensional
affine pieces. These formulas apply when the selected emission and hit
stay on the indicated inertial segments.

For a two-mouth example take $v=1/2$, $\gamma=(1-v^2)^{-1/2}$ in
one lab frame. Their lab coordinates $(t,x,y)$ are
$$
A(\tau)=(\gamma\tau,+\gamma v\tau,1),\qquad
B(\tau)=(\gamma\tau-1,-\gamma v\tau,0).
$$
Identify equal proper clocks. After entering $A(\tau)$ and exiting at
$B(\tau)$, the available lab time to reach $A(\tau)$ is 1 and the
required spatial distance is $\sqrt{1+4\gamma^2v^2\tau^2}$. Thus the
one-traversal earliest return equals $\tau$ exactly at 0 and exceeds
$\tau$ everywhere else. The opposite traversal cannot close by itself
since its equal-clock ambient target is in the lab past. The transverse
separation stays positive in the receiver rest frame, so $F$ is smooth
and strictly convex and $F'(0)=1$. In particular the tangency survives
restriction to a kink-free finite segment with 0 in its interior and
room for the hit. Replacing $-1$ in $B$ by $-(1+e)$, $e>0$, gives the
two boundaries
$$\tau=\pm\frac{\sqrt{(1+e)^2-1}}{2\gamma v}.$$
The central open interval has strict returns. For $-1<e<0$ there are
none. This example has binary-exact input velocities and offsets at
contact. Testing only worldline kinks or looking only for sign changes
would miss its unique null horizon.

## 5. Enclosures for inertial and accelerated worldlines

Treat each supplied binary64 parameter as its exact dyadic value.
For $+,-,\times,/$ enclose the extreme endpoint expressions using
IEEE rounded operations followed by the adjacent representables
toward minus and plus infinity. Division through zero and indeterminate
extended-real operations can widen to the whole line. Square uses the
minimum absolute value (zero if the interval crosses zero). Square root
on the nonnegative part uses the correctly rounded square root and
outward rounding. These rules follow from monotonicity on the relevant
sign intervals and the nearest-rounding error bound, including
subnormal values. Standard-library hyperbolic sine and cosine have
unspecified precision. Moving their results out by one ULP would leave
a gap in the proof. [Rust floating-point function guarantees](https://doc.rust-lang.org/std/primitive.f64.html#method.sinh)

Instead, halve each nonnegative scalar argument exactly to $z\le1/2$.
In the series $\sum_{j\ge0} z^{2j}/(2j+i)!$, $i=0,1,2$, terms are
nonnegative and successive ratios are at most $1/8$. Eight terms plus
an interval from zero to twice the first omitted term enclose the
infinite sum. Restore the scale by the doubling identities
$\sinh(2z)=2\sinh(z)\cosh(z)$ and $\cosh(2z)=1+2\sinh^2(z)$, using
interval operations throughout. Odd/even symmetry and scalar
monotonicity give the range on a signed interval. Overflow can retain
an infinite upper bound. Thus one-ULP *elementary* expansion produces
a proof even when the propagated result spans many ULPs.

For an initial unit future four-velocity $U$ and a unit spacelike normal
$N$ orthogonal to it, fixed proper acceleration $a>0$ gives
$$
X(s)=X(0)+U\,\frac{\sinh(as)}a+N\,\frac{\cosh(as)-1}a .
$$
Indeed its derivative has Minkowski norm $-1$ and its second derivative
has norm squared $a^2$. Build $N$ by boosting a normalized initial
rest-frame direction. Use the series above or the half-angle identity
for $\cosh(as)-1$ near zero. Initial events at piecewise joins inherit
the preceding position enclosure. A supplied or continued velocity is
a new binary64 initial condition. This permits both cruise and Rindler
legs in three spatial dimensions, with accelerations such as
$2.3$ or $10$ times the supplied Earth-gravity conversion.

For an inertial receiver with velocity $v$, relative source displacement
$(\Delta t,\Delta x)$ and $r=\Delta x-v\Delta t$, the proper-time hit
relative to its origin is the sum of its rest-frame source time
$\gamma(\Delta t-v\cdot\Delta x)$ and rest-frame radius
$\sqrt{|r|^2+\gamma^2(v\cdot r)^2}$. All inputs and operations are
enclosed. For a Rindler receiver, use its increasing cone margin
$t(s)-t_P-|x(s)-x_P|$. A strictly negative upper bound proves the hit
is later. A nonnegative lower bound proves it has been reached.
Bisection with those predicates brackets the earliest hit, including
clipping to birth or failure by death. Spatial box correlations can
widen the enclosure, but each accepted endpoint has its own sign
proof. For an interval of emitting proper times FIFO permits evaluation
at its two ends even across segment joins. Include $+\infty$ when a
missed lifetime is possible.

In each layer interval labels enclose earliest proper-clock arrivals.
Transfer then ambient evaluation preserves containment. Componentwise
minimum of enclosures encloses the minimum of all true arrivals. A
finite upper predecessor supplies a single realizable upper-bound path
on replay. The minimizing lower predecessor may be different. For a
window $[a,b]$ and a starting throat $i$, let $L_i$ enclose from below
the earliest return over the nonempty layers and all feasible seeds
in the window. If every $L_i>b$ (or exceeds that seed window's own
clipped right endpoint), every return has positive slack. One test prunes
the whole window over **all** walks, including long cycles. Otherwise
subdivide from left to right. A feasible return by its fixed seed
certifies a causal witness. Strict ambient schedules require checking
the intervening times too. When subdivision reaches its resolution
or adjacent representables, retain ambiguous windows. The first
certified return and any preceding ambiguity enclose first contact.
An exact tangency can remain unresolved at every floating-point
precision. A small positive margin can also remain unresolved.

If $W$ windows are visited, each costs $O(V H (V+m))$ graph operations
over all starting throats (or $O(HV^3)$ for the implicit dense transition
scan), plus the receiver-oracle cost per transition. The certified solver
uses $O(HV)$ working predecessor/label storage per seed, plus the search
stack and reported windows. It caches $O(M^2)$ parallel-inertial shifts.
When all mouths coast together, a preliminary bounded additive relaxation
of the lower shifts uses $O(V^2)$ edge storage and $O(HV^3)$ operations.
An everywhere-positive lower slack in the complete coasting lines
certifies clearance on any restricted lifetime in one window. A receiver with $S$ segments costs $O(S)$
segment examinations, with a fixed finite bisection budget per Rindler
segment. Window count depends on resolution and conditioning. This is
a polynomial **per-window** bound, with no assertion of a polynomial
exact decision for smooth grazing.

## 6. Stationary certificates

A stationary throat contributes its signed rational jump and a straight
ambient leg contributes a nonnegative Euclidean length. The mouth
difference graph contains the throat edges and the two directed ambient
chords between distinct mouths. Concatenating successive ambient legs
can only cost more than their direct chord by the triangle inequality.
All-source rational Bellman–Ford detects a negative cycle or constructs
feasible potentials. At convergence the reduced weights are nonnegative,
so a zero cycle uses only tight arcs. To exclude constant identifications
require at least one positive-length tight ambient arc on that cycle.
One can detect it by giving these arcs weight $-1$ and every other tight
arc weight zero and applying Bellman–Ford again. A strict negative cycle
takes precedence over a null cycle elsewhere. In a reciprocal matching
at distinct sites this implements the three possibilities at
$\kappa^*<1$, $=1$ and $>1$.

The certificate checker verifies the throat inequalities exactly
(reciprocity forces equality). For $\kappa=p/q\ge0$, compare
$$q^2(\psi_i-\psi_j)^2\quad\text{with}\quad p^2\sum_k(x_{ik}-x_{jk})^2.$$
All operations are rational even for irrational chord lengths. A slope
can attain the claimed certificate bound $\kappa$. Strict spacelikeness
requires $\kappa<1$. Co-located points must have the same potential.
This verifies a submitted potential independently of the search.

For lengths given by rational bounds, first verify each bound by squaring.
A negative upper cycle certifies a strict violation. Feasible potentials
for all lower weights exclude negative cycles and permit a null cycle
only on lower-tight arcs whose geometric bounds are attained. For exact
rational lengths this takes a constant number of Bellman–Ford calls.
For rational coordinates the implementation also refines non-square
chords using integer square roots. A positive sum of square roots of
rationals can be rational only if all summands are rational. Indeed an
irrational summand has a sign-changing automorphism in the multiquadratic
splitting field. It maps every other summand to itself or its negative,
so strictly decreases the sum. Thus a genuine zero cycle has exact
rational chord bounds. There are finitely many simple cycles. Eventually
the bounds distinguish every nonzero sign, which proves termination apart
from resource exhaustion. Each precision costs $O(M(M^2+V))$ rational
relaxations and $O(M^2+V)$ space. Refinement count for general radicals
is a separate arithmetic cost.

## 7. Solver interfaces

| Problem | Library call | Result |
|---|---|---|
| Exact 1+1D geometry | `NullWorldline::new`, `ExactFifoNetwork::from_worldlines` | Rational Doppler/null charts and a graph with all allowed ambient hops |
| Bounded return on a specified clock | `ExactFifoNetwork::horizon` | Minimum slack and earliest nonpositive departure, each with transition IDs and entry times |
| All-time exact decision | `ExactFifoNetwork::chronology_anywhere` | Clear, causal-only, or an all-legs-timelike witness |
| Higher-dimensional finite clocks | `PiecewiseWorldline::push_rindler`, `WorldlineNetwork::scan_fifo` | Certified clearance, a witnessed return, or outstanding contact intervals |
| Rational stationary coordinates | `ExactStationaryNetwork::classify_exact`, `cycle_slack_exact`, `verify_cycle_violation_exact`, `verify_foliation_exact` | Three-way classification, slack enclosures and independent checks |

Pass explicit mouth lifetimes to `from_worldlines_with_lifetimes` to
intersect each throat window with its source lifetime and its exit lifetime
pulled back by the signed offset. The exact line solver lives in [fifo.rs](src/fifo.rs). The validated geometry
and network algorithms live in [spacetime.rs](src/spacetime.rs) and
[worldline_net.rs](src/worldline_net.rs). The compatibility entry
`scan_all_simple_cycles` returns representative diagnostics per starting
throat, including the validated search result for that starting throat. Its historical hop-count
argument no longer truncates the decision. Its margin samples are estimates.
Use `scan_fifo` to distinguish outstanding windows from certified clearance.
Use `scan_cycle` for a scalar diagnostic of a particular named itinerary.
`cycle_entry_times` replays its entry clocks with intermediate opening
waits. The game has a separate victim-clock replay that assumes immediate
transfer at each intermediate entry. A game event requiring such a wait
therefore needs that consumer to use the replay API.

The stationary [exact module](src/exact.rs) accepts rationals directly.
The [stationary network adapter](src/static_net.rs) verifies the stored
binary64 values as exact dyadics. For decimal distinctions below binary64
resolution, construct the rational model from the original data.
