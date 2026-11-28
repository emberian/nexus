pub mod chronodynamics;
pub mod exact;
pub mod fifo;
pub mod galaxy;
pub mod game;
pub mod griefing;
pub mod nexus_canon;
pub mod spacetime;
pub mod static_net;
pub mod wasm_api;
pub mod worldline_net;

#[cfg(test)]
mod fifo_embedding_tests {
    use crate::fifo::{ClockWindow, ExactFifoNetwork, ExactThroat, NullWorldline};
    use num_rational::BigRational as Q;

    fn integer(n: i64) -> Q {
        Q::from_integer(n.into())
    }

    fn station(mouths: &mut Vec<NullWorldline>, time: i64, position: i64) -> usize {
        let id = mouths.len();
        mouths.push(
            NullWorldline::new(integer(time), integer(position), integer(1), vec![]).unwrap(),
        );
        id
    }

    fn pair(throats: &mut Vec<ExactThroat>, from: usize, to: usize) -> usize {
        let id = throats.len();
        for (from, to, inverse) in [(from, to, id + 1), (to, from, id)] {
            throats.push(ExactThroat {
                from,
                to,
                offset: integer(0),
                window: ClockWindow::default(),
                zero_delay_inverse: Some(inverse),
            });
        }
        id
    }

    #[test]
    fn fifo_reciprocal_gadgets_preserve_a_minimization_breakpoint() {
        let mut mouths = Vec::new();
        let mut throats = Vec::new();
        // A point-to-point query starts by traversing a throat, and ends
        // upon reaching another entrance. Each probe gets an isolated mate.
        let feed = station(&mut mouths, 0, -50_000);
        let source = station(&mut mouths, 0, 0);
        let destination = station(&mut mouths, 0, 30_000);
        let drain = station(&mut mouths, 0, 80_000);
        let start = pair(&mut throats, feed, source);
        let end = pair(&mut throats, destination, drain);

        // Two abstract edges have rightward arrival maps 2t+2 and t/2+5.
        // The private L,R stations are 300 apart. Their clocks give a
        // rightward null ray zero proper-clock delay and a leftward ray 600.
        let half = Q::new(1.into(), 2.into());
        let mut routes = Vec::new();
        for (x_cluster, pad, setback, slope, intercept) in
            [(10_000, 1, 32, integer(2), 2), (20_000, 3, 64, half, 5)]
        {
            let p = station(&mut mouths, pad, pad);
            let l = station(&mut mouths, 0, x_cluster);
            let r = station(&mut mouths, 300, x_cluster + 300);
            let q = mouths.len();
            mouths.push(
                NullWorldline::new(
                    integer(intercept - setback),
                    integer(30_000 - setback),
                    integer(1),
                    vec![(integer(-1), slope.recip()), (integer(5), integer(1))],
                )
                .unwrap(),
            );
            routes.push([pair(&mut throats, p, l), pair(&mut throats, r, q)]);
        }

        // The physical constructor includes every ambient connection and
        // both directions of each pair. There are no test-only routing edges.
        let net = ExactFifoNetwork::from_worldlines(&mouths, &throats).unwrap();
        for (t, expected, winner) in [
            (0, integer(2), Some(0)),
            (1, integer(4), Some(0)),
            (2, integer(6), None),
            (3, Q::new(13.into(), 2.into()), Some(1)),
            (4, integer(7), Some(1)),
        ] {
            let path = net
                .earliest_arrival(start, end, &integer(t))
                .unwrap()
                .unwrap();
            assert_eq!(path.arrival, expected);
            if let Some(winner) = winner {
                let states: Vec<_> = path
                    .edges
                    .iter()
                    .map(|&edge| net.endpoints(edge).unwrap().1)
                    .collect();
                let [first, second] = routes[winner];
                assert_eq!(states, [first, second, end]);
            }
        }
    }
}
