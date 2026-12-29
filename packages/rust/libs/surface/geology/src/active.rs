//! Active tectonic features: collisions, subduction arcs, flat slabs, ridges, transforms, rifts, LIPs, and hotspot tracks.

use crate::*;

impl B<'_> {
    // ---------------------------------------------------------------- active features

    /// Of two colliding continents, the one that goes under: the smaller, which rode in
    /// behind ocean floor already subducting under the larger (India, Arabia), unless the
    /// other rides over an ocean slab nearby, hot and weak above it (Taiwan's Luzon arc).
    pub(crate) fn lower_and_upper(&self, s: &BoundarySegment, a: Side, b: Side, arc_fronts: &BTreeMap<u32, Vec<Cell>>) -> (Side, Side) {
        let weak = |side: Side| {
            let Some(front) = arc_fronts.get(&side.plate) else { return 0.0 };
            let near = self.reach(front, ARC_WEAKENED_KM, |c| self.owner[c as usize] == side.plate);
            let edge: Vec<Cell> = s.cells.iter().copied().filter(|&c| self.owner[c as usize] == side.plate).collect();
            edge.iter().filter(|c| near.contains_key(c)).count() as f64 / edge.len().max(1) as f64
        };
        let (wa, wb) = (weak(a), weak(b));
        if (wa - wb).abs() > 0.5 {
            return if wa > wb { (b, a) } else { (a, b) };
        }
        let size = |side: Side| (self.info.get(&side.plate).map_or(0.0, |i| i.cont_area_km2), side.plate);
        if size(a) < size(b) { (a, b) } else { (b, a) }
    }

    /// The overriding plate and its boundary cells at every subduction under it.
    pub(crate) fn arc_fronts(&self, segments: &[BoundarySegment]) -> BTreeMap<u32, Vec<Cell>> {
        let mut fronts: BTreeMap<u32, Vec<Cell>> = BTreeMap::new();
        for (i, s) in segments.iter().enumerate().filter(|(_, s)| s.kind == BoundaryKind::Convergent) {
            if let Some((_, over)) = self.subduction(i) {
                fronts.entry(over.plate).or_default().extend(s.cells.iter().copied().filter(|&c| self.owner[c as usize] == over.plate));
            }
        }
        fronts
    }

    /// The subducting and overriding sides of a convergent boundary with ocean floor on at
    /// least one side (`None` for two continents).
    pub(crate) fn subduction(&self, i: usize) -> Option<(Side, Side)> {
        let (a, b) = self.sides(i);
        match (a.continental, b.continental) {
            (true, true) => None,
            (false, true) => Some((a, b)),
            (true, false) => Some((b, a)),
            // An island arc's ground stays up; else the older (denser) ocean floor sinks.
            (false, false) if (a.share - b.share).abs() >= ARC_GROUND_MARGIN => Some(if a.share < b.share { (a, b) } else { (b, a) }),
            (false, false) => Some(if a.ocean_age > b.ocean_age || (a.ocean_age == b.ocean_age && a.plate < b.plate) { (a, b) } else { (b, a) }),
        }
    }

    pub(crate) fn collision_orogens(&mut self, segments: &[BoundarySegment]) {
        let arc_fronts = self.arc_fronts(segments);
        let (owner, crust, grid) = (self.owner, self.crust, self.grid);
        let continental_on = |plate: u32| move |c: Cell| owner[c as usize] == plate && crust[c as usize] == CrustType::Continental;
        for (i, s) in segments.iter().enumerate() {
            if s.kind != BoundaryKind::Convergent || s.rate_cm_yr < pc::COLLISION_MIN_RATE_CM_PER_YEAR {
                continue;
            }
            let (a, b) = self.sides(i);
            if !(a.continental && b.continental) {
                continue;
            }
            let (lower, upper) = self.lower_and_upper(s, a, b, &arc_fronts);
            // Where continent meets continent, a front range on the upper plate built from the
            // normal convergence where each place meets the front, and a foreland basin.
            let colliding = self.colliding(i, s, lower.plate, upper.plate);
            let rate = self.front_rates(&edge_rates(s, |c| owner[c as usize] == upper.plate && colliding.contains(&c)));
            let depth = rate.values().map(|&r| pc::Collision::at_rate(r).range_km).fold(0.0, f64::max);
            // Belts swell and pinch along their length, so their edges are not parallel to a
            // straight boundary.
            let swell = |c: Cell| (1.0 + 1.6 * self.width_noise.fbm(grid.center(c), 6.0, 3)).clamp(0.8, 1.2);
            let mut range: BTreeMap<i64, Vec<Cell>> = BTreeMap::new();
            for (c, (d, src)) in self.nearest(&rate.keys().copied().collect::<Vec<_>>(), depth * 1.2, continental_on(upper.plate)) {
                if d <= pc::Collision::at_rate(rate[&src]).range_km * swell(c) {
                    range.entry(rate_step(rate[&src])).or_default().push(c);
                }
            }
            let shape = pc::Collision::at_rate(s.rate_cm_yr);
            let lower_edge: Vec<Cell> = s.cells.iter().copied().filter(|&c| owner[c as usize] == lower.plate && colliding.contains(&c)).collect();
            let foreland = Self::cells_of(&self.reach(&lower_edge, shape.foreland_km, continental_on(lower.plate)), |_, _| true);
            self.push(foreland, pc::foreland_basin(s.rate_cm_yr, shape.foreland_km), Some(i), collision_age(s.rate_cm_yr) * 0.5);
            for (step, mut cells) in range {
                cells.sort_unstable();
                let r = step_rate(step);
                self.push(cells, pc::collision_orogen(r, pc::Collision::at_rate(r).range_km), Some(i), collision_age(r));
            }
        }
    }

    /// Each slab's two ends, for each of its edge cells keyed by the plate going down: a
    /// slab is one plate's trench cells under continents or arcs, chained where they lie
    /// within [`pc::SLAB_JOIN_KM`] (across the microplates over it: the Nazca slab runs
    /// under South America, the Altiplano and the North Andes), its ends the farthest-apart
    /// pair, found in two sweeps.
    pub(crate) fn slab_ends(&self, fronts: &[Front]) -> BTreeMap<(u32, Cell), (UnitVec3, UnitVec3)> {
        let mut by_plate: BTreeMap<u32, Vec<Cell>> = BTreeMap::new();
        for f in fronts.iter().filter(|f| f.colliding.is_empty()) {
            by_plate.entry(f.driver).or_default().extend(f.s.cells.iter().copied().filter(|&c| self.owner[c as usize] == f.plate));
        }
        let join = pc::SLAB_JOIN_KM / self.r;
        let mut out = BTreeMap::new();
        for (driver, mut cells) in by_plate {
            cells.sort_unstable();
            cells.dedup();
            let pts: Vec<UnitVec3> = cells.iter().map(|&c| self.grid.center(c)).collect();
            let mut seen = vec![false; pts.len()];
            for start in 0..pts.len() {
                if seen[start] {
                    continue;
                }
                // One slab: everything chained to `start`.
                seen[start] = true;
                let mut slab = vec![start];
                let mut k = 0;
                while k < slab.len() {
                    let p = pts[slab[k]];
                    for (q, pq) in pts.iter().enumerate() {
                        if !seen[q] && p.angle_to(*pq) <= join {
                            seen[q] = true;
                            slab.push(q);
                        }
                    }
                    k += 1;
                }
                let far = |from: UnitVec3| slab.iter().map(|&q| pts[q]).max_by(|a, b| from.angle_to(*a).total_cmp(&from.angle_to(*b))).unwrap_or(from);
                let a = far(pts[start]);
                let b = far(a);
                for &q in &slab {
                    out.insert((driver, cells[q]), (a, b));
                }
            }
        }
        out
    }

    /// How fully the middle of a wide slab holds its trench, 0 at a slab's end to 1 at
    /// [`pc::SLAB_EDGE_KM`] in: mantle flows round a slab's ends, so its trench rolls back
    /// there and stands still mid-slab, where the plate advancing on it shortens most
    /// (Schellart et al. 2007; the central Andes over the Nazca slab's middle).
    pub(crate) fn slab_middle(&self, c: Cell, ends: Option<&(UnitVec3, UnitVec3)>) -> f64 {
        let Some(&(a, b)) = ends else { return 1.0 };
        let p = self.grid.center(c);
        smoothstep(0.0, pc::SLAB_EDGE_KM / self.r, p.angle_to(a).min(p.angle_to(b)))
    }

    /// How well the slab of `under` anchors its trench at edge cell `c` ([`pc::slab_anchor`]
    /// of the oldest ocean floor of `under` within two cells); fully where no age is known.
    pub(crate) fn slab_anchor(&self, c: Cell, under: u32) -> f64 {
        let Some(age) = self.age else { return 1.0 };
        let mut near: Vec<Cell> = self.grid.neighbors(c).iter().collect();
        for n in near.clone() {
            near.extend(self.grid.neighbors(n).iter());
        }
        let slab = near.into_iter().filter(|&n| self.owner[n as usize] == under && self.crust[n as usize] == CrustType::Oceanic).map(|n| f64::from(age[n as usize])).fold(f64::NAN, f64::max);
        if slab.is_nan() { 1.0 } else { pc::slab_anchor(slab) }
    }

    /// Each edge cell's normal convergence averaged within [`pc::FRONT_RATE_KM`], cm/yr.
    pub(crate) fn front_rates(&self, at: &BTreeMap<Cell, f64>) -> BTreeMap<Cell, f64> {
        let pts: Vec<(Cell, UnitVec3, f64)> = at.iter().map(|(&c, &r)| (c, self.grid.center(c), r)).collect();
        let reach = pc::FRONT_RATE_KM / self.r;
        pts.iter()
            .map(|&(c, p, _)| {
                let near: Vec<f64> = pts.iter().filter(|q| q.1.angle_to(p) <= reach).map(|q| q.2).collect();
                (c, near.iter().sum::<f64>() / near.len() as f64)
            })
            .collect()
    }

    pub(crate) fn arc_systems(&mut self, segments: &[BoundarySegment]) {
        for (i, s) in segments.iter().enumerate() {
            if s.kind != BoundaryKind::Convergent {
                continue;
            }
            let Some((sub, over)) = self.subduction(i) else { continue };
            let rate = s.rate_cm_yr;
            let age = (1500.0 / (rate * 10.0).max(5.0)).clamp(5.0, 120.0);
            // Trench: on the subducting plate, at the boundary.
            let t = self.reach(&s.cells, pc::OCEAN_TRENCH_WIDTH_KM / 2.0, |_| true);
            let trench = Self::cells_of(&t, |c, _| self.owner[c as usize] == sub.plate);
            self.push(trench, pc::ocean_trench(rate, s.length_km), Some(i), age);
            if over.continental {
                self.andean_margin(i, s, sub.plate, over.plate, age);
                continue;
            }
            // Wedge → forearc → arc → backarc, stepping into the overriding plate.
            let w1 = pc::rate_scaled(pc::ACCRETIONARY_WEDGE_BASE_WIDTH_KM, pc::ACCRETIONARY_WEDGE_WIDTH_FACTOR, pc::ACCRETIONARY_WEDGE_MAX_MULTIPLIER, rate);
            let w2 = pc::rate_scaled(pc::FOREARC_BASIN_BASE_WIDTH_KM, pc::FOREARC_BASIN_WIDTH_FACTOR, pc::FOREARC_BASIN_MAX_MULTIPLIER, rate);
            let w3 = pc::rate_scaled(pc::VOLCANIC_ARC_BASE_WIDTH_KM, pc::VOLCANIC_ARC_WIDTH_FACTOR, pc::VOLCANIC_ARC_MAX_MULTIPLIER, rate);
            let w4 = pc::rate_scaled(pc::BACKARC_BASIN_BASE_WIDTH_KM, pc::BACKARC_BASIN_WIDTH_FACTOR, pc::BACKARC_BASIN_MAX_MULTIPLIER, rate);
            let backarc = self.plate_area(sub.plate) > pc::BACKARC_BASIN_MIN_PLATE_AREA_KM2 || self.plate_area(over.plate) > pc::BACKARC_BASIN_MIN_PLATE_AREA_KM2;
            let total = w1 + w2 + w3 + if backarc { w4 } else { 0.0 };
            let sources: Vec<Cell> = s.cells.iter().copied().filter(|&c| self.owner[c as usize] == over.plate).collect();
            let m = self.reach(&sources, total, |c| self.owner[c as usize] == over.plate);
            let band = |lo: f64, hi: f64| Self::cells_of(&m, |_, d| d > lo && d <= hi);
            let wedge = Self::cells_of(&m, |_, d| d <= w1);
            let fore = band(w1, w1 + w2);
            let arc = band(w1 + w2, w1 + w2 + w3);
            self.push(wedge, pc::accretionary_wedge(rate, w1), Some(i), age);
            self.push(fore, pc::forearc_basin(s.length_km), Some(i), age);
            self.push(arc, pc::volcanic_arc(rate, s.length_km), Some(i), age);
            if backarc {
                let ba = band(w1 + w2 + w3, total);
                self.push(ba, pc::backarc_basin(s.length_km), Some(i), age * 0.5);
            }
        }
    }

    /// Wedge → forearc → cordillera → (plateau) → retroarc foreland, stepping into a
    /// continental upper plate (see [`pc::ANDEAN_WEDGE_BASE_WIDTH_KM`]). The plateau stands
    /// only where the slab entering the nearest stretch of trench is old, but not very old.
    /// Plateau and foreland are built on continental crust only.
    fn andean_margin(&mut self, i: usize, s: &BoundarySegment, sub: u32, over: u32, age: f64) {
        let rate = s.rate_cm_yr;
        let scaled = |base: f64| pc::rate_scaled(base, pc::ACCRETIONARY_WEDGE_WIDTH_FACTOR, pc::ACCRETIONARY_WEDGE_MAX_MULTIPLIER, rate);
        let (w1, w2, w3, w5) = (scaled(pc::ANDEAN_WEDGE_BASE_WIDTH_KM), scaled(pc::ANDEAN_FOREARC_BASE_WIDTH_KM), scaled(pc::ANDEAN_ARC_BASE_WIDTH_KM), scaled(pc::RETROARC_FORELAND_BASE_WIDTH_KM));
        let w4 = if rate >= pc::ANDEAN_PLATEAU_MIN_RATE_CM_PER_YEAR { scaled(pc::ANDEAN_PLATEAU_BASE_WIDTH_KM) } else { 0.0 };
        let arc_end = w1 + w2 + w3;
        let total = arc_end + 1.3 * w4 + w5;
        let (owner, crust) = (self.owner, self.crust);
        let on = |plate: u32| move |c: Cell| owner[c as usize] == plate;
        let edge = |plate: u32| -> Vec<Cell> { s.cells.iter().copied().filter(|&c| owner[c as usize] == plate).collect() };
        let continental = |c: Cell| crust[c as usize] == CrustType::Continental;
        let m = self.reach(&edge(over), total, on(over));
        // Slab age where it enters the trench, carried inland from the nearest trench cell.
        let slab: Vec<Cell> = edge(sub).into_iter().filter(|&c| !continental(c)).collect();
        let near = self.nearest(&slab, total + self.r * self.grid.spacing_rad(), on(over));
        let slab_age = |c: Cell| near.get(&c).zip(self.age).map(|(&(_, src), a)| f64::from(a[src as usize]));
        let old = |c: Cell| w4 > 0.0 && slab_age(c).is_some_and(|t| (pc::ANDEAN_PLATEAU_MIN_SLAB_AGE_MA..=pc::ANDEAN_PLATEAU_MAX_SLAB_AGE_MA).contains(&t));
        let (wn, grid) = (&self.width_noise, self.grid);
        let swell = |c: Cell| (1.0 + 1.6 * wn.fbm(grid.center(c), 6.0, 3)).clamp(0.7, 1.3);
        let back = |c: Cell| if old(c) { arc_end + w4 * swell(c) } else { arc_end };
        let band = |lo: f64, hi: f64| Self::cells_of(&m, |_, d| d > lo && d <= hi);
        let wedge = Self::cells_of(&m, |_, d| d <= w1);
        let fore = band(w1, w1 + w2);
        let arc = band(w1 + w2, arc_end);
        let plateau = Self::cells_of(&m, |c, d| d > arc_end && d <= back(c) && continental(c));
        let foreland = Self::cells_of(&m, |c, d| d > back(c) && d <= back(c) + w5 && continental(c));
        self.push(foreland, pc::foreland_basin(rate, w5), Some(i), age * 0.5);
        self.push(plateau, pc::andean_plateau(rate, w4), Some(i), age);
        self.push(wedge, pc::accretionary_wedge(rate, w1), Some(i), age);
        self.push(fore, pc::forearc_basin(w2), Some(i), age);
        self.push(arc, pc::volcanic_arc(rate, s.length_km), Some(i), age);
    }

    /// Block uplifts far inland of an Andean margin where the slab runs flat. Today's flat
    /// slabs lie where a ridge or plateau on the down-going plate reaches the trench (the
    /// Juan Fernández Ridge under the Sierras Pampeanas); a long margin with none arriving now
    /// may carry an older one's uplifts farther inland, standing for a history the model
    /// does not run (the Laramide Rockies).
    pub(crate) fn flat_slabs(&mut self, segments: &[BoundarySegment]) {
        let buoyant: Vec<Cell> =
            self.regions.iter().filter(|(_, p)| matches!(p.kind, GeologicProvince::OceanicHotspotTrack | GeologicProvince::OceanicPlateau)).flat_map(|(cells, _)| cells.iter().copied()).collect();
        for (i, s) in segments.iter().enumerate() {
            if s.kind != BoundaryKind::Convergent {
                continue;
            }
            let Some((sub, over)) = self.subduction(i) else { continue };
            if !over.continental {
                continue;
            }
            let (owner, crust) = (self.owner, self.crust);
            let trench: Vec<Cell> = s.cells.iter().copied().filter(|&c| owner[c as usize] == sub.plate).collect();
            let front: Vec<Cell> = s.cells.iter().copied().filter(|&c| owner[c as usize] == over.plate).collect();
            if trench.is_empty() || front.is_empty() {
                continue;
            }
            let arriving = self.reach(&buoyant.iter().copied().filter(|&c| owner[c as usize] == sub.plate).collect::<Vec<_>>(), pc::FLAT_SLAB_ARRIVAL_KM, |c| owner[c as usize] == sub.plate);
            let centres: Vec<Cell> = trench.iter().copied().filter(|c| arriving.contains_key(c)).collect();
            let (centres, half_length, near, far, age) = if !centres.is_empty() {
                (centres, pc::FLAT_SLAB_HALF_LENGTH_KM, pc::FLAT_SLAB_NEAR_KM, pc::FLAT_SLAB_FAR_KM, 0.0)
            } else if s.length_km >= pc::FOSSIL_FLAT_SLAB_MIN_MARGIN_KM && self.rng.r#gen::<f64>() < pc::FOSSIL_FLAT_SLAB_PROBABILITY {
                let centre = trench[self.rng.gen_range(0..trench.len())];
                let (h0, h1) = pc::FOSSIL_FLAT_SLAB_HALF_LENGTH_KM;
                let (a0, a1) = pc::FOSSIL_FLAT_SLAB_AGE_MA;
                (vec![centre], h0 + (h1 - h0) * self.rng.r#gen::<f64>(), pc::FOSSIL_FLAT_SLAB_NEAR_KM, pc::FOSSIL_FLAT_SLAB_FAR_KM, a0 + (a1 - a0) * self.rng.r#gen::<f64>())
            } else {
                continue;
            };
            let near_trench = self.nearest(&front, far, |c| owner[c as usize] == over.plate);
            // Far inland straight from the margin too: a bent margin brings its arc near.
            let cells: Vec<Cell> = near_trench
                .iter()
                .filter(|&(&c, &(d, src))| crust[c as usize] == CrustType::Continental && d > near && centres.iter().any(|&k| self.km(src, k) <= half_length))
                .map(|(&c, _)| c)
                .filter(|&c| s.cells.iter().all(|&m| self.km(c, m) > near))
                .collect();
            if cells.is_empty() {
                continue;
            }
            // Over a flat slab now, the arc dies: no slab lies under it at depth to melt.
            if age == 0.0 {
                let arc: BTreeSet<Cell> = self.regions.iter().filter(|(_, p)| p.kind == GeologicProvince::VolcanicArc && p.boundary == Some(i)).flat_map(|(cells, _)| cells.iter().copied()).collect();
                let gap = near_trench.iter().filter(|&(c, &(_, src))| arc.contains(c) && centres.iter().any(|&k| self.km(src, k) <= half_length)).map(|(&c, _)| c).collect::<Vec<Cell>>();
                self.arc_gaps.extend(gap);
            }
            let at = self.grid.center(centres[centres.len() / 2]);
            self.events.push(Event {
                t_ma: age,
                kind: EventKind::FlatSlab,
                at: Place::Point { at },
                magnitude: s.rate_cm_yr,
                causes: vec![],
                note: if age > 0.0 { "a past flat slab lifted these block ranges".into() } else { "a ridge or plateau arriving at the trench flattens the slab".into() },
            });
            self.push(cells, pc::basement_uplift(s.rate_cm_yr, far - near), Some(i), age);
        }
    }

    pub(crate) fn oceanic_overlays(&mut self, segments: &[BoundarySegment]) {
        for (i, s) in segments.iter().enumerate() {
            let (a, b) = self.sides(i);
            if s.kind == BoundaryKind::Divergent && !a.continental && !b.continental {
                let r = s.rate_cm_yr;
                let half = if r > pc::SPREADING_RATE_FAST {
                    pc::RIDGE_HALF_WIDTH_FAST_KM
                } else if r > pc::SPREADING_RATE_MEDIUM {
                    pc::RIDGE_HALF_WIDTH_MEDIUM_KM
                } else if r > pc::SPREADING_RATE_SLOW {
                    pc::RIDGE_HALF_WIDTH_SLOW_KM
                } else {
                    pc::RIDGE_HALF_WIDTH_ULTRASLOW_KM
                };
                let cells = Self::cells_of(&self.reach(&s.cells, half, |_| true), |_, _| true);
                self.push(cells, pc::mid_ocean_ridge(r, s.length_km), Some(i), 0.0);
            }
        }
        for (i, s) in segments.iter().enumerate() {
            let (a, b) = self.sides(i);
            if s.kind == BoundaryKind::Transform && (!a.continental || !b.continental) {
                let cells = Self::cells_of(&self.reach(&s.cells, pc::FRACTURE_ZONE_HALF_WIDTH_KM, |_| true), |_, _| true);
                let age = (s.length_km * 0.3 / (s.rate_cm_yr * 10.0).max(5.0)).clamp(2.0, 60.0);
                self.push(cells, pc::oceanic_fracture_zone(s.length_km), Some(i), age);
            }
        }
    }

    /// Rifts open between continents, but do not cut across belts already built at a
    /// convergent margin: a short divergent stretch on an arc microplate's edge (PB2002's
    /// Altiplano) is not the East African rift.
    pub(crate) fn continental_rifts(&mut self, segments: &[BoundarySegment]) {
        use GeologicProvince as G;
        let active: std::collections::HashSet<Cell> = self
            .regions
            .iter()
            .filter(|(_, p)| matches!(p.kind, G::CollisionOrogen | G::OrogenicPlateau | G::ForelandBasin | G::VolcanicArc | G::ForearcBasin | G::AccretionaryWedge | G::OceanTrench))
            .flat_map(|(cells, _)| cells.iter().copied())
            .collect();
        for (i, s) in segments.iter().enumerate() {
            if s.kind != BoundaryKind::Divergent {
                continue;
            }
            let (a, b) = self.sides(i);
            if a.continental && b.continental {
                let half = pc::RIFT_MIN_HALF_WIDTH_KM + self.rng.r#gen::<f64>() * pc::RIFT_HALF_WIDTH_RANGE_KM;
                let cells = Self::cells_of(&self.reach(&s.cells, half, |_| true), |c, _| !active.contains(&c));
                let age = (300.0 / (s.rate_cm_yr * 10.0).max(5.0)).clamp(2.0, 40.0);
                self.push(cells, pc::continental_rift(s.rate_cm_yr, s.length_km), Some(i), age);
            }
        }
    }

    pub(crate) fn large_igneous_provinces(&mut self, probability: f64) {
        let keys: Vec<u32> = self.info.keys().copied().collect();
        for k in keys {
            if self.rng.r#gen::<f64>() >= probability {
                continue;
            }
            let (kind, area, pool) = {
                let i = &self.info[&k];
                if i.kind == CrustType::Continental {
                    (GeologicProvince::ContinentalFloodBasalt, i.cont_area_km2 * pc::CONTINENTAL_FLOOD_BASALT_AREA_FRACTION, i.cont.clone())
                } else {
                    (GeologicProvince::OceanicPlateau, (i.area_km2 - i.cont_area_km2) * pc::OCEANIC_PLATEAU_AREA_FRACTION, i.ocean.clone())
                }
            };
            let area = area.min(pc::LIP_MAX_AREA_KM2);
            let interior: Vec<Cell> = pool.iter().copied().filter(|&c| self.edge_dist_km[c as usize] > 300.0).collect();
            let age = 15.0 + self.rng.r#gen::<f64>() * 235.0;
            if interior.is_empty() || area < 50_000.0 {
                continue;
            }
            let c0 = interior[self.rng.gen_range(0..interior.len())];
            let radius = (area / std::f64::consts::PI).sqrt();
            let crust0 = self.crust[c0 as usize];
            let m = self.reach(&[c0], radius * 1.3, |c| self.owner[c as usize] == k && self.crust[c as usize] == crust0);
            let p0 = self.grid.center(c0);
            let cells = Self::cells_of(&m, |c, d| {
                let b = p0.bearing_to(self.grid.center(c)).to_radians();
                d < radius * (1.0 + 0.25 * (b * 3.0 + 1.0).sin() + 0.1 * (b * 5.0).cos())
            });
            let a = self.area(&cells);
            let mut prov = if kind == GeologicProvince::ContinentalFloodBasalt { pc::continental_flood_basalt(a) } else { pc::oceanic_plateau(a) };
            prov.anchor = Some(p0);
            self.events.push(Event {
                t_ma: age.round(),
                kind: EventKind::LargeIgneousProvince,
                at: Place::Point { at: p0 },
                magnitude: a,
                causes: vec![],
                note: format!("{} erupts", kind_name(kind)),
            });
            self.push(cells, prov, None, age);
        }
    }

    /// A track behind every plume, on the plate passing over it (`plumes`: each plume's
    /// strength at its cell).
    pub(crate) fn hotspot_tracks(&mut self, plumes: &[f32]) {
        for h in self.grid.cells().filter(|&c| plumes[c as usize] > 0.0) {
            let k = self.owner[h as usize];
            let oceanic = self.crust[h as usize] == CrustType::Oceanic;
            let (t_span, max_len, half_w) = if oceanic {
                (pc::HOTSPOT_OCEANIC_MIN_AGE_MA + self.rng.r#gen::<f64>() * pc::HOTSPOT_OCEANIC_AGE_RANGE_MA, pc::HOTSPOT_OCEANIC_MAX_LENGTH_KM, pc::HOTSPOT_OCEANIC_HALF_WIDTH_KM)
            } else {
                (pc::HOTSPOT_CONTINENTAL_MIN_AGE_MA + self.rng.r#gen::<f64>() * pc::HOTSPOT_CONTINENTAL_AGE_RANGE_MA, pc::HOTSPOT_CONTINENTAL_MAX_LENGTH_KM, pc::HOTSPOT_CONTINENTAL_HALF_WIDTH_KM)
            };
            let Some(plate) = self.plates.table.get(Key(u64::from(k))) else { continue };
            let ph = self.grid.center(h);
            let speed_km_myr = plate.velocity_km_per_myr(ph, self.r).norm();
            let length = (speed_km_myr * t_span).min(max_len);
            if length < pc::HOTSPOT_MIN_VISIBLE_LENGTH_KM || speed_km_myr <= 0.0 {
                continue;
            }
            // Volcanoes formed t Myr ago have since ridden the plate's rotation away from
            // the fixed hotspot, so the track is the hotspot carried forward by the plate.
            let t_len = length / speed_km_myr;
            let step_myr = (self.grid.spacing_rad() * 0.5 * self.r / speed_km_myr).max(1e-3);
            let mut track = vec![h];
            let mut t = step_myr;
            while t <= t_len {
                let q = ph.rotate_about(plate.euler_pole, (plate.rate_deg_per_myr * t).to_radians());
                let c = self.grid.locate(q);
                if self.owner[c as usize] != k {
                    break;
                }
                if track.last() != Some(&c) {
                    track.push(c);
                }
                t += step_myr;
            }
            let cells = Self::cells_of(&self.reach(&track, half_w, |_| true), |_, _| true);
            let mut prov = if oceanic { pc::oceanic_hotspot_track(length) } else { pc::continental_hotspot_track(length) };
            prov.anchor = Some(ph);
            self.events.push(Event {
                t_ma: (t_len * 10.0).round() / 10.0,
                kind: EventKind::HotspotTrack,
                at: Place::Point { at: ph },
                magnitude: length,
                causes: vec![],
                note: "hotspot track begins; active end is the youngest".into(),
            });
            self.push(cells, prov, None, t_len);
        }
    }
}
