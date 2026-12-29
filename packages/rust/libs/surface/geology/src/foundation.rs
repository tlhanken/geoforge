//! Foundation geology layers: abyssal plains, cratons/platforms, passive margins, paleo-orogens, sutures, and inland push ranges.

use crate::*;

impl B<'_> {
    // ---------------------------------------------------------------- foundation layers

    pub(crate) fn oceanic_base(&mut self) {
        let items: Vec<(Vec<Cell>, f64)> = self.info.values().filter(|i| !i.ocean.is_empty()).map(|i| (i.ocean.clone(), i.area_km2)).collect();
        for (cells, area) in items {
            let age = self.age.map_or(80.0, |a| cells.iter().map(|&c| f64::from(a[c as usize])).sum::<f64>() / cells.len() as f64);
            self.push(cells, pc::abyssal_plain(area), None, age);
        }
    }

    pub(crate) fn stable_continental_base(&mut self) {
        let plates: Vec<u32> = self.info.iter().filter(|(_, i)| !i.cont.is_empty()).map(|(&k, _)| k).collect();
        for k in plates {
            let (cont, cont_area) = {
                let i = &self.info[&k];
                (i.cont.clone(), i.cont_area_km2)
            };
            self.push(cont.clone(), pc::platform(cont_area), None, 500.0);
            // Shields: noisy spherical caps around the continental centroid, or, on a large
            // continent, around points spread along its long axis, each keeping to its own side.
            let Some(centroid) = UnitVec3::centroid(cont.iter().map(|&c| self.grid.center(c))) else { continue };
            let nearest = |p: UnitVec3| self.grid.center(*cont.iter().min_by(|&&a, &&b| p.angle_to(self.grid.center(a)).total_cmp(&p.angle_to(self.grid.center(b)))).unwrap_or(&cont[0]));
            let n = if cont_area >= pc::THREE_CRATON_MIN_AREA_KM2 {
                3
            } else if cont_area >= pc::TWO_CRATON_MIN_AREA_KM2 {
                2
            } else {
                1
            };
            let centres: Vec<UnitVec3> = if n == 1 {
                vec![nearest(centroid)]
            } else {
                let far = |p: UnitVec3| cont.iter().map(|&c| self.grid.center(c)).max_by(|a, b| p.angle_to(*a).total_cmp(&p.angle_to(*b))).unwrap_or(p);
                let (a, b) = (far(centroid), far(far(centroid)));
                let span = a.angle_to(b);
                (0..n).map(|j| nearest(a.travel(a.bearing_to(b), span * (0.2 + 0.6 * j as f64 / (n - 1) as f64)))).collect()
            };
            let target = cont_area * pc::SHIELD_AREA_FRACTION / n as f64;
            let theta = (1.0 - target / (2.0 * std::f64::consts::PI * self.r * self.r)).clamp(-1.0, 1.0).acos();
            let max_age = self.age.map_or(2500.0, |a| cont.iter().map(|&c| f64::from(a[c as usize])).fold(0.0, f64::max));
            let mut all = Vec::new();
            let mut shields = Vec::new();
            for (j, &pc0) in centres.iter().enumerate() {
                let shield: Vec<Cell> = cont
                    .iter()
                    .copied()
                    .filter(|&c| {
                        let q = self.grid.center(c);
                        let b = pc0.bearing_to(q).to_radians();
                        let noise = (b * 3.0).sin() * 0.2 + (b * 7.0).cos() * 0.1;
                        let own = centres.iter().enumerate().all(|(o, other)| o == j || pc0.angle_to(q) <= other.angle_to(q));
                        own && pc0.angle_to(q) < theta * (1.0 + noise)
                    })
                    .collect();
                let mut prov = pc::craton(self.area(&shield));
                prov.anchor = Some(pc0);
                all.extend_from_slice(&shield);
                shields.push(shield.clone());
                self.push(shield, prov, None, max_age);
            }
            let middle = UnitVec3::centroid(centres.iter().copied()).unwrap_or(centres[0]);
            self.cratons.insert(k, (middle, all));
            self.shields.insert(k, (shields, max_age));
            self.disc_basin_draws(cont_area, cont.len());
        }
    }

    /// The discs that the past's sags replaced as interior basins drew from the province
    /// stream; they are drawn still, so every feature drawn after them keeps its place.
    fn disc_basin_draws(&mut self, cont_area_km2: f64, cells: usize) {
        if cont_area_km2 > 3_000_000.0 && self.rng.r#gen::<f64>() < 0.15 {
            let _ = self.rng.gen_range(0..cells);
        }
    }

    /// Where the past's old rifts failed on ground that has stood still since (a craton, a
    /// platform, a worn-down belt older than the rift), the sag sediment has filled is an
    /// interior basin, one per connected stretch as old as its rift. `sags` is when each
    /// cell's rift failed, Ma.
    pub(crate) fn interior_basins(&mut self, sags: &[Option<f64>]) {
        let mut stands: Vec<Option<(GeologicProvince, f64)>> = vec![None; self.grid.len()];
        for (cells, prov) in &self.regions {
            cells.iter().for_each(|&c| stands[c as usize] = Some((prov.kind, prov.age_ma)));
        }
        let mut age: Vec<Option<f64>> = sags.to_vec();
        for (a, s) in age.iter_mut().zip(&stands) {
            let still = |failed: f64| match s {
                None | Some((GeologicProvince::Craton | GeologicProvince::Platform, _)) => true,
                Some((GeologicProvince::PaleoOrogen, belt)) => *belt > failed,
                Some(_) => false,
            };
            *a = a.filter(|&failed| still(failed));
        }
        for start in 0..age.len() {
            let Some(failed) = age[start].take() else { continue };
            let (mut basin, mut open) = (Vec::new(), vec![start as Cell]);
            while let Some(c) = open.pop() {
                basin.push(c);
                for n in self.grid.neighbors(c).iter() {
                    if age[n as usize] == Some(failed) {
                        age[n as usize] = None;
                        open.push(n);
                    }
                }
            }
            basin.sort_unstable();
            let area = self.area(&basin);
            self.push(basin, pc::intracratonic_basin(area), None, failed);
        }
    }

    pub(crate) fn passive_margins(&mut self, segments: &[BoundarySegment]) {
        for (i, s) in segments.iter().enumerate() {
            let (a, b) = self.sides(i);
            if !a.continental && !b.continental {
                continue;
            }
            let w = if s.kind == BoundaryKind::Divergent { pc::PASSIVE_MARGIN_DIVERGENT_WIDTH_KM } else { pc::PASSIVE_MARGIN_OTHER_WIDTH_KM };
            let m = self.reach(&s.cells, w, |_| true);
            let cells = Self::cells_of(&m, |c, _| self.crust[c as usize] == CrustType::Continental);
            self.push(cells, pc::extended_crust(s.length_km), Some(i), 150.0);
        }
        // Coastlines inside a plate (authored or mixed-crust plates) are passive margins too.
        let interior_edges: Vec<Cell> = self
            .grid
            .cells()
            .filter(|&c| {
                self.crust[c as usize] == CrustType::Continental
                    && self.grid.neighbors(c).iter().any(|n| self.owner[n as usize] == self.owner[c as usize] && self.crust[n as usize] == CrustType::Oceanic)
            })
            .collect();
        if !interior_edges.is_empty() {
            let m = self.reach(&interior_edges, 250.0, |c| self.crust[c as usize] == CrustType::Continental);
            let cells = Self::cells_of(&m, |_, _| true);
            let len = cells.len() as f64;
            self.push(cells, pc::extended_crust(len), None, 150.0);
        }
    }

    /// Old worn-down belts through the ground accreted to a craton, parallel to it and the
    /// coast (the Appalachians, the Tasmanides), on the side with most ground beyond the
    /// craton (a large continent's second elsewhere, older); they wander, swell, pinch and
    /// break, and never cross a craton or each other.
    pub(crate) fn paleo_orogens(&mut self, blocks: &Partition<Block>, seed: u64) {
        const BINS: usize = 72;
        let plates: Vec<(u32, f64)> = self.info.iter().filter(|(_, i)| i.cont_area_km2 >= pc::PALEO_OROGEN_MIN_AREA_KM2).map(|(&k, i)| (k, i.area_km2)).collect();
        self.midline_suture_draws();
        let mut taken: std::collections::HashSet<Cell> = std::collections::HashSet::new();
        self.sutures(blocks, seed, &mut taken);
        for (k, area) in plates {
            let Some((centre, craton)) = self.cratons.get(&k).cloned() else { continue };
            let in_craton: std::collections::HashSet<Cell> = craton.iter().copied().collect();
            let (owner, crust, grid) = (self.owner, self.crust, self.grid);
            let continental = |c: Cell| owner[c as usize] == k && crust[c as usize] == CrustType::Continental;
            let rim: Vec<Cell> = craton.iter().copied().filter(|&c| grid.neighbors(c).iter().any(|n| continental(n) && !in_craton.contains(&n))).collect();
            if rim.is_empty() {
                continue;
            }
            let out = self.reach(&rim, f64::INFINITY, |c| continental(c) && !in_craton.contains(&c));
            let bin = |c: Cell| ((centre.bearing_to(grid.center(c)).rem_euclid(360.0) / 360.0 * BINS as f64) as usize).min(BINS - 1);
            // How far the accreted ground reaches beyond the craton, by direction, smoothed.
            // Ground running out to an active margin is that margin's foreland (the Amazon
            // behind the Andes) and counts for little; old belts face passive coasts.
            let mut reach = [(0.0f64, Cell::MAX); BINS];
            for (&c, &d) in &out {
                let r = &mut reach[bin(c)];
                if d > r.0 || (d == r.0 && c < r.1) {
                    *r = (d, c);
                }
            }
            let reach: Vec<f64> = reach.iter().map(|&(d, c)| if c != Cell::MAX && self.edge_dist_km[c as usize] < pc::PALEO_OROGEN_ACTIVE_MARGIN_KM { d * 0.25 } else { d }).collect();
            let room: Vec<f64> = (0..BINS).map(|b| (0..5).map(|o| reach[(b + BINS + o - 2) % BINS]).sum::<f64>() / 5.0).collect();
            let n = if area > pc::HOTSPOT_LARGE_PLATE_THRESHOLD_KM2 { pc::PALEO_OROGEN_COUNT_LARGE } else { pc::PALEO_OROGEN_COUNT_MEDIUM };
            let mut used: Vec<usize> = Vec::new();
            for j in 0..n {
                let half = pc::PALEO_OROGEN_MIN_HALF_ARC_DEG + self.rng.r#gen::<f64>() * pc::PALEO_OROGEN_HALF_ARC_RANGE_DEG;
                let hb = (half / 360.0 * BINS as f64).round() as usize;
                let apart = |b: usize| used.iter().all(|&u| (b + BINS - u) % BINS > BINS / 4 && (u + BINS - b) % BINS > BINS / 4);
                let sector_room = |b: usize| (0..=2 * hb).map(|o| room[(b + BINS + o - hb) % BINS].min(pc::PALEO_OROGEN_MAX_ROOM_KM)).sum::<f64>();
                let Some(toward) = (0..BINS).filter(|&b| apart(b)).max_by(|&a, &b| sector_room(a).total_cmp(&sector_room(b)).then(b.cmp(&a))) else { break };
                used.push(toward);
                let toward_deg = (toward as f64 + 0.5) * 360.0 / BINS as f64;
                let (lo, hi) = if j == 0 { pc::PALEO_OROGEN_OUTER_SHARE } else { pc::PALEO_OROGEN_INNER_SHARE };
                let share = lo + self.rng.r#gen::<f64>() * (hi - lo);
                let width = pc::PALEO_OROGEN_MIN_WIDTH_KM + self.rng.r#gen::<f64>() * pc::PALEO_OROGEN_WIDTH_RANGE_KM;
                let age = if j == 0 { 300.0 + self.rng.r#gen::<f64>() * 400.0 } else { 700.0 + self.rng.r#gen::<f64>() * 500.0 };
                // Two smooth fields along the belt: where its axis lies, and how wide it is.
                let wander = geoforge_surface_common::noise::TerrainNoise::new(self.rng.r#gen());
                let swell = geoforge_surface_common::noise::TerrainNoise::new(self.rng.r#gen());
                let mut cells: Vec<Cell> = out
                    .iter()
                    .filter(|(c, _)| !taken.contains(*c))
                    .filter_map(|(&c, &d)| {
                        let q = grid.center(c);
                        let off = ((centre.bearing_to(q) - toward_deg + 540.0).rem_euclid(360.0) - 180.0).abs();
                        let r = room[bin(c)];
                        if off >= half || r < pc::PALEO_OROGEN_MIN_ROOM_KM {
                            return None;
                        }
                        let ends = smoothstep(0.0, 0.25, 1.0 - off / half).sqrt();
                        let axis = share * r * (1.0 + 0.4 * wander.fbm(q, 4.0, 2));
                        // Swells to half again its width, pinches to half (never wider than the
                        // ground allows), and breaks where the noise is lowest.
                        let sw = swell.fbm(q, 6.0, 2);
                        let w = if sw < -0.35 { 0.0 } else { (width * (1.0 + 1.5 * sw).clamp(0.5, 1.5)).min(0.6 * r) * ends };
                        ((d - axis).abs() <= w / 2.0).then_some(c)
                    })
                    .collect();
                cells.sort_unstable();
                if self.area(&cells) < 50_000.0 {
                    continue;
                }
                taken.extend(cells.iter().copied());
                let mid = UnitVec3::centroid(cells.iter().map(|&c| self.grid.center(c))).unwrap_or(UnitVec3::NORTH);
                self.events.push(Event {
                    t_ma: age.round(),
                    kind: EventKind::PaleoOrogeny,
                    at: Place::Point { at: mid },
                    magnitude: width,
                    causes: vec![],
                    note: "ancient mountain belt, now eroded".into(),
                });
                self.push(cells, pc::paleo_orogen(width), None, age);
            }
        }
    }

    /// A worn-down belt over each painted belt's continental ground, as old as the belt.
    pub(crate) fn painted_belts(&mut self, blocks: &Partition<Block>) {
        for (key, cells) in blocks.cells_by_owner() {
            let Some(row) = blocks.table.get(key).filter(|r| r.kind == BlockKind::Belt) else { continue };
            let cells: Vec<Cell> = cells.into_iter().filter(|&c| self.crust[c as usize] == CrustType::Continental).collect();
            // A band's width: its area over half its edge's length.
            let edge = cells.iter().filter(|&&c| self.grid.neighbors(c).iter().any(|n| blocks.owner.values[n as usize] != key.0 as u32)).count();
            let width = 2.0 * self.area(&cells) / (edge.max(1) as f64 * self.grid.spacing_rad() * self.r);
            self.push(cells, pc::paleo_orogen(width), None, row.age_ma);
        }
    }

    /// The midline sutures that block sutures replaced drew four numbers for each pair of
    /// neighbouring cratons from the province stream; they are drawn still, so every feature
    /// drawn after them (belts, hotspots, flood basalts, flat slabs) keeps its place.
    fn midline_suture_draws(&mut self) {
        let pairs: usize = self.shields.values().map(|(s, _)| s.len().saturating_sub(1)).sum();
        for _ in 0..pairs {
            let _: (f64, f64, u64, u64) = (self.rng.r#gen(), self.rng.r#gen(), self.rng.r#gen(), self.rng.r#gen());
        }
    }

    /// Where blocks were welded together, a worn-down belt runs along their shared edge, as
    /// old as the younger of the two (the Urals, the Trans-Hudson, the Grenville front). The
    /// belt swells, pinches and breaks along its length; it keeps off a craton's shield unless
    /// two cratons meet.
    fn sutures(&mut self, blocks: &Partition<Block>, seed: u64, taken: &mut std::collections::HashSet<Cell>) {
        let (grid, crust) = (self.grid, self.crust);
        let o = &blocks.owner.values;
        let mut seams: BTreeMap<(u32, u32), Vec<Cell>> = BTreeMap::new();
        for c in blocks::seams(grid, blocks) {
            for n in grid.neighbors(c).iter() {
                let (a, b) = (o[c as usize], o[n as usize]);
                if b != 0 && b != a {
                    seams.entry((a.min(b), a.max(b))).or_default().push(c);
                }
            }
        }
        let mut rng = StdRng::seed_from_u64(seed ^ 0x5u64.rotate_left(60));
        let row = |k: u32| blocks.table.get(Key(u64::from(k))).cloned();
        for ((a, b), mut seam) in seams {
            seam.sort_unstable();
            seam.dedup();
            let (Some(ra), Some(rb)) = (row(a), row(b)) else { continue };
            if ra.kind == BlockKind::Belt || rb.kind == BlockKind::Belt {
                continue;
            }
            let cratons = ra.kind == BlockKind::Craton && rb.kind == BlockKind::Craton;
            let (w0, w1) = pc::SUTURE_WIDTH_KM;
            let width = w0 + (w1 - w0) * rng.r#gen::<f64>();
            let (a0, a1) = pc::SUTURE_AGE_MA;
            let age = if cratons { a0 + (a1 - a0) * rng.r#gen::<f64>() } else { ra.age_ma.min(rb.age_ma).clamp(a0, a1) };
            let swell = geoforge_surface_common::noise::TerrainNoise::new(rng.r#gen());
            let allowed = |c: Cell| {
                let k = o[c as usize];
                crust[c as usize] == CrustType::Continental && (k == a || k == b) && (cratons || row(k).is_some_and(|r| r.kind != BlockKind::Craton))
            };
            let near = self.reach(&seam, w1 * 0.75, allowed);
            let cells = Self::cells_of(&near, |c, d| {
                let sw = swell.fbm(grid.center(c), 6.0, 2);
                allowed(c) && sw >= -0.35 && d <= width / 2.0 * (1.0 + 0.8 * sw).clamp(0.5, 1.5) && !taken.contains(&c)
            });
            if self.area(&cells) < 50_000.0 {
                continue;
            }
            taken.extend(cells.iter().copied());
            let mid = UnitVec3::centroid(cells.iter().map(|&c| grid.center(c))).unwrap_or(UnitVec3::NORTH);
            self.events.push(Event {
                t_ma: age.round(),
                kind: EventKind::PaleoOrogeny,
                at: Place::Point { at: mid },
                magnitude: width,
                causes: vec![],
                note: "two old blocks welded together; the belt is worn down".into(),
            });
            self.push(cells, pc::paleo_orogen(width), None, age);
        }
    }

    /// Where the push (see [`Self::push_field`]) exceeds a cell's strength (a seam's, else
    /// its block's), ranges, one per block; where a collision's exceeds it by
    /// [`pc::PLATEAU_EXCESS`], a plateau. Cratons never rise.
    pub(crate) fn inland_ranges(&mut self, segments: &[BoundarySegment], blocks: &Partition<Block>) {
        let o = &blocks.owner.values;
        let strain = self.push_field(segments, |c| blocks.table.get(Key(u64::from(o[c as usize]))).map_or(0.0, |r| r.strength));
        let push = strain.push;
        self.shortening = strain.shortening;
        self.extension = strain.extension;
        self.stretch = strain.stretch;
        let weak = |k: u32| blocks.table.get(Key(u64::from(k))).filter(|r| r.kind != BlockKind::Craton);
        let seams = self.reach(&blocks::seams(self.grid, blocks), pc::SEAM_WIDTH_KM, |c| o[c as usize] != 0);
        let mut ranges: BTreeMap<u32, Vec<(Cell, f64, f64)>> = BTreeMap::new();
        let mut plateaus: BTreeMap<(usize, i64, u32), Vec<Cell>> = BTreeMap::new();
        for (c, at) in push {
            let k = o[c as usize];
            let Some(row) = weak(k) else { continue };
            let strength = if seams.contains_key(&c) { row.strength.min(pc::SEAM_STRENGTH) } else { row.strength };
            let excess = at.push - strength;
            if excess > 0.0 {
                self.squeeze.push(geoforge_crust::Squeeze { cell: c, segment: at.segment, excess, share: at.share, collision: at.collision });
            }
            if at.collision && excess >= pc::PLATEAU_EXCESS {
                plateaus.entry((at.segment, rate_step(at.rate), pc::plateau_step(excess))).or_default().push(c);
            } else if excess > 0.0 {
                ranges.entry(k).or_default().push((c, excess, at.rate));
            }
        }
        for range in ranges.into_values() {
            self.inland_range(&range);
        }
        for ((i, step, lift), cells) in plateaus {
            let r = step_rate(step);
            let excess = pc::PLATEAU_EXCESS + (f64::from(lift) + 0.5) * pc::RANGE_STEP;
            self.push(cells, pc::squeezed_plateau(r, excess), Some(i), collision_age(r));
        }
    }

    /// Every convergent edge's push into the continent behind it, the strongest where several
    /// reach: the normal convergence at the edge over [`pc::PUSH_RATE_REF_CM_PER_YEAR`] (an
    /// ocean slab's by [`pc::SLAB_PUSH_SHARE`]), fading with distance as weak ground soaks it
    /// up and strong ground passes it on ([`pc::push_loss`] of `strength`), and with the
    /// angle off the way the edge drives, so a front pushes ahead and not past its ends.
    /// A plate pulling away from its trench over a slab instead stretches its back-arc.
    fn push_field(&self, segments: &[BoundarySegment], strength: impl Fn(Cell) -> f64) -> Strain {
        let arc_fronts = self.arc_fronts(segments);
        let (owner, crust) = (self.owner, self.crust);
        let mut shortening = BTreeMap::new();
        let mut extension = BTreeMap::new();
        let mut backarc: HashMap<Cell, (f64, geoforge_crust::Stretch)> = HashMap::new();
        let mut field: BTreeMap<Cell, Push> = BTreeMap::new();
        let fronts: Vec<Front> = segments
            .iter()
            .enumerate()
            .filter(|(_, s)| s.kind == BoundaryKind::Convergent && s.rate_cm_yr > 0.0)
            .map(|(i, s)| {
                let (a, b) = self.sides(i);
                match self.subduction(i) {
                    None => {
                        let (lower, upper) = self.lower_and_upper(s, a, b, &arc_fronts);
                        Front { i, s, plate: upper.plate, driver: lower.plate, colliding: self.colliding(i, s, lower.plate, upper.plate), pushes: true }
                    }
                    // Only a plate with continent at its edge pushes; any plate over a slab
                    // stretches its back-arc.
                    Some((under, over)) => Front { i, s, plate: over.plate, driver: under.plate, colliding: HashSet::new(), pushes: over.continental },
                }
            })
            .collect();
        let ends = self.slab_ends(&fronts);
        for Front { i, s, plate, driver, colliding, pushes } in fronts {
            let rates = self.front_rates(&edge_rates(s, |c| owner[c as usize] == plate));
            let p0 = |c: Cell| {
                let share = if colliding.contains(&c) { 1.0 } else { pc::SLAB_PUSH_SHARE };
                share * (rates[&c] / pc::PUSH_RATE_REF_CM_PER_YEAR).min(pc::PUSH_MAX)
            };
            let top = rates.keys().map(|&c| p0(c)).fold(0.0, f64::max);
            if top <= 0.0 {
                continue;
            }
            let reach = pc::push_reach_km(rates.values().copied().fold(0.0, f64::max), !colliding.is_empty());
            // Each edge cell starts as far back as its push falls short of the strongest, so
            // the nearest start is the strongest push.
            let starts: Vec<(Cell, f64)> = rates.keys().filter(|&&c| p0(c) > 0.0).map(|&c| (c, reach * (top / p0(c)).ln())).collect();
            let velocity = |k: u32, c: Cell| self.plates.table.get(Key(u64::from(k))).map_or(geoforge_core::geom::Vec3::default(), |pl| pl.velocity_km_per_myr(self.grid.center(c), self.r));
            // How well the slab anchors its trench along each stretch of a slab edge.
            let anchor: BTreeMap<Cell, f64> = rates.keys().map(|&c| (c, if colliding.is_empty() { self.slab_anchor(c, driver) * self.slab_middle(c, ends.get(&(driver, c))) } else { 1.0 })).collect();
            // The shortening kept in the crust over the edge's age: a collision's convergence,
            // or how fast the plate over a slab advances on its trench, as far as the slab
            // anchors it (km/Myr is 0.1 cm/yr).
            let kept = if colliding.is_empty() {
                // Averaged along the edge, each cell by its width, cm/yr (km/Myr is 0.1 cm/yr).
                let (mut sum, mut len) = (0.0, 0.0);
                for &c in rates.keys() {
                    let (v, w) = (velocity(plate, c), self.grid.area_sr(c).sqrt());
                    sum += w * anchor[&c] * (velocity(driver, c) - v).normalized().map_or(0.0, |d| -v.dot(d.v()));
                    len += w;
                }
                let advance = sum / len.max(f64::MIN_POSITIVE) / 10.0;
                if advance < 0.0 {
                    // A slab rolls back freely but barely advances, so all of the plate's
                    // retreat its slab anchors opens the back-arc, over its latest episode.
                    extension.insert(i, (-advance).min(s.rate_cm_yr) * 10.0 * self.edge_age_myr[i].min(pc::BACKARC_EPISODE_MYR));
                    let edge: Vec<(Cell, f64)> = rates.keys().map(|&c| (c, 0.0)).collect();
                    // Back-arc basins already opened take their share with the continent.
                    let ground = |c: Cell| (owner[c as usize] == plate).then_some(1.0);
                    for (c, (d, _)) in self.nearest_from(&edge, pc::BACKARC_KM.2, ground) {
                        let weight = pc::backarc_share(d);
                        if weight > 0.0 && backarc.get(&c).is_none_or(|&(e, _)| d < e) {
                            backarc.insert(c, (d, geoforge_crust::Stretch { cell: c, segment: i, weight }));
                        }
                    }
                }
                advance.clamp(0.0, s.rate_cm_yr) * pc::SLAB_KEPT_SHARE
            } else {
                s.rate_cm_yr * pc::KEPT_SHARE
            };
            if !pushes {
                continue;
            }
            // cm/yr is 10 km/Myr.
            shortening.insert(i, kept * 10.0 * self.edge_age_myr[i]);
            let cost = |c: Cell| (owner[c as usize] == plate && crust[c as usize] == CrustType::Continental).then(|| pc::push_loss(strength(c)));
            for (c, (d, src)) in self.nearest_from(&starts, 4.0 * reach, cost) {
                let push = top * (-d / reach).exp() * ahead(self.grid.center(src), self.grid.center(c), velocity(driver, src) - velocity(plate, src));
                if field.get(&c).is_none_or(|e| push > e.push) {
                    field.insert(c, Push { push, rate: rates[&src], collision: colliding.contains(&src), segment: i, share: anchor[&src] });
                }
            }
        }
        let mut stretch: Vec<geoforge_crust::Stretch> = backarc.into_values().map(|(_, s)| s).collect();
        stretch.sort_unstable_by_key(|s| s.cell);
        Strain { push: field, shortening, extension, stretch }
    }

    /// One block's range from its cells' excess and push rate: an event, and provinces in
    /// steps of excess (see [`pc::range_step`]), so its height falls away with the push.
    fn inland_range(&mut self, range: &[(Cell, f64, f64)]) {
        let cells: Vec<Cell> = range.iter().map(|r| r.0).collect();
        if self.area(&cells) < 50_000.0 {
            return;
        }
        let excess = range.iter().map(|r| r.1).sum::<f64>() / range.len() as f64;
        let rate = range.iter().map(|r| r.2).fold(0.0, f64::max);
        let at = UnitVec3::centroid(cells.iter().map(|&c| self.grid.center(c))).unwrap_or(UnitVec3::NORTH);
        self.events.push(Event {
            t_ma: 0.0,
            kind: EventKind::InlandUplift,
            at: Place::Point { at },
            magnitude: excess,
            causes: vec![],
            note: "a distant plate edge squeezes weak old blocks into ranges".into(),
        });
        let mut steps: BTreeMap<u32, Vec<Cell>> = BTreeMap::new();
        for &(c, e, _) in range {
            steps.entry(pc::range_step(e)).or_default().push(c);
        }
        for (step, cells) in steps {
            self.push(cells, pc::inland_range(rate, pc::step_excess(step)), None, 0.0);
        }
    }
}
