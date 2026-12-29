//! Why a town stands where it does.

use crate::haul::BOATS_M3_S;
use geoforge_analysis::ground::Ground;
use geoforge_core::grid::Cell;
use geoforge_core::shapes::Network;
use geoforge_names::Naming;
use geoforge_products::surface::{RiverNode, RiverReach};

/// A tributary that carries small boats, m³/s.
const TRIBUTARY_M3_S: f64 = 30.0;

/// What a place has to draw a town, most telling first.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Draw {
    RiverMouth,
    Confluence,
    Harbour,
    RiverPort,
    Lake,
}

impl Draw {
    #[must_use]
    pub fn name(self) -> &'static str {
        match self {
            Draw::RiverMouth => "river mouth",
            Draw::Confluence => "meeting of rivers",
            Draw::Harbour => "harbour",
            Draw::RiverPort => "river port",
            Draw::Lake => "lake shore",
        }
    }

    /// What a town there is named for.
    #[must_use]
    pub fn naming(self) -> Naming {
        match self {
            Draw::RiverMouth | Draw::Harbour => Naming::Harbour,
            Draw::Confluence | Draw::RiverPort | Draw::Lake => Naming::River,
        }
    }

    /// How many times likelier a town is to stand there than on plain land as good: a navigable
    /// river made a city half as likely again in Europe from 800 to 1800 (Bosker and Buringh
    /// 2017), and 39% of its cities of 1500 were by the sea where 24% of its people were.
    fn pull(self) -> f64 {
        match self {
            Draw::RiverMouth => 4.5,
            Draw::Confluence => 1.3,
            Draw::Harbour => 3.5,
            Draw::RiverPort => 1.15,
            Draw::Lake => 1.2,
        }
    }
}

/// Every cell's draw, by its waters.
pub struct Sites {
    pub draw: Vec<Option<Draw>>,
    /// The flow of the greatest river through each cell, m³/s.
    pub river_m3_s: Vec<f64>,
}

impl Sites {
    #[must_use]
    pub fn new(g: &Ground, rivers: &Network<RiverNode, RiverReach>) -> Self {
        let mut river_m3_s = vec![0.0f64; g.len()];
        let mut meeting = vec![0u8; g.len()];
        for n in rivers.nodes.rows.values() {
            let c = n.cell as usize;
            river_m3_s[c] = river_m3_s[c].max(n.discharge_m3_s);
        }
        for r in rivers.edges.iter().filter(|r| r.attrs.discharge_m3_s >= TRIBUTARY_M3_S) {
            if let Some(n) = rivers.nodes.get(r.to) {
                meeting[n.cell as usize] += 1;
            }
        }
        let draw = (0..g.len())
            .map(|c| {
                if g.sea[c] {
                    return None;
                }
                let beside = |what: &dyn Fn(usize) -> bool| g.grid.neighbors(c as Cell).iter().any(|n| what(n as usize));
                let (coast, boats) = (beside(&|n| g.sea[n]), river_m3_s[c] >= BOATS_M3_S);
                match (coast, boats) {
                    (true, true) => Some(Draw::RiverMouth),
                    (false, true) if meeting[c] >= 2 => Some(Draw::Confluence),
                    (true, false) => Some(Draw::Harbour),
                    (false, true) => Some(Draw::RiverPort),
                    _ if beside(&|n| g.biome[n] == "lake") => Some(Draw::Lake),
                    _ => None,
                }
            })
            .collect();
        Self { draw, river_m3_s }
    }

    /// How much bigger a town at `c` grows for its waters than for the people about it alone.
    #[must_use]
    pub fn thrives(&self, c: usize) -> f64 {
        match self.draw[c] {
            Some(Draw::RiverMouth) => 2.0,
            Some(Draw::Harbour) => 1.7,
            Some(Draw::Confluence | Draw::RiverPort) => 1.1,
            Some(Draw::Lake) => 1.1,
            None => 0.75,
        }
    }

    /// How strongly `c` draws a town, plain land being 1.
    #[must_use]
    pub fn pull(&self, c: usize) -> f64 {
        self.draw[c].map_or(1.0, Draw::pull)
    }
}
