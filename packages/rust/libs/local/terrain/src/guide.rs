//! What the world says of the ground at any point: its heights bent into a smooth lie of the land
//! and roughened as much as its relief says, its rivers given courses and valleys, and its
//! climate. All of it depends on the point alone, whichever map asks.

use geoforge_body::BodyContext;
use geoforge_core::Error;
use geoforge_core::geom::UnitVec3;
use geoforge_core::grid::{AnyGrid, Cell, EquirectGrid, Grid};
use geoforge_core::product::ProductId;
use geoforge_core::seed::Seed;
use geoforge_products::Products;
use geoforge_surface_common::easing::smoothstep;
use geoforge_surface_common::noise::TerrainNoise;
use std::collections::HashMap;
use std::sync::OnceLock;

/// How far the lie of the land is bent, of a world cell, and over what distance.
const BENT: f64 = 0.75;
const BENT_OVER: f64 = 1.7;
const BENT_OCTAVES: u32 = 4;
/// How far the lie of the land is eased between the world's heights rather than run through them.
const EASED: f64 = 0.6;
/// Noise for each metre of relief, m, before rain wears it, and what the rain will take off it on
/// the whole, of the relief.
const ROUGH: f64 = 0.8;
const WORN: f64 = 0.15;
/// The most the ground between valleys starts above the world's height for the valleys to leave
/// that the middling one, of the relief; and places looked at along a world cell to tell how much.
const MOST_LIFT: f64 = 1.5;
const LOOKS: u32 = 6;
/// The longest swell of the roughness, km, and its octaves.
const SWELL_KM: f64 = 24.0;
const OCTAVES: u32 = 7;
/// How far below the middling height of its cell a river runs, of the relief.
const SUNK: f64 = 0.35;
/// The least height of a river's bed above the sea, m.
const LEAST_BED_M: f64 = 0.5;
/// A river's valley floor, km to a side for a flow of 1 m³/s (it widens with its root), and how
/// far its sides reach beyond.
const FLOOR_KM: f64 = 0.012;
const SIDES_KM: f64 = 5.5;
/// How much rougher a valley's side is for its height, against the relief.
const BROKEN: f64 = 0.5;
/// How unevenly wide a valley is, and over what distance, km.
const UNEVEN: f64 = 1.6;
const UNEVEN_KM: f64 = 9.0;
/// How far a river cuts the corner where its world cells turn, of the turn.
const CUTS_CORNERS: f64 = 0.2;
const CUTS: usize = 2;
/// How far a river strays from the straight, of the way between two world cells, in long
/// bends and short.
const STRAYS: [(f64, f64); 3] = [(0.24, 1.3), (0.11, 4.0), (0.03, 8.0)];
/// How ragged a coast is, m of height, and over what distance, km.
const RAGGED_M: f64 = 14.0;
const RAGGED_KM: f64 = 7.0;
/// Dry land stands no lower than about this, m.
const SHORE_M: f64 = 2.0;
/// Steps a river's course takes between two world cells.
const STEPS: usize = 120;

/// A stretch of a river's course: its middle, the bed there, m, and its flow, m³/s.
#[derive(Debug, Clone, Copy)]
pub struct Reach {
    pub at: UnitVec3,
    pub bed_m: f64,
    pub flow_m3_s: f64,
}

/// A river between two world cells, upstream to down.
#[derive(Debug, Clone)]
pub struct Course {
    pub reaches: Vec<Reach>,
    /// The world cell it leaves and the one it comes to.
    pub from: Cell,
    pub to: Cell,
    /// The cell where the river it is part of ends, in the sea or a greater river: the same all down it.
    pub river: Cell,
    /// Its reaches some at a time: the middle of each span and how far it goes from there, of the
    /// world's radius.
    spans: Vec<(UnitVec3, f64)>,
}

/// Reaches to a span.
const SPAN: usize = 12;

impl Course {
    fn new(reaches: Vec<Reach>, from: Cell, to: Cell, river: Cell) -> Self {
        let span = |run: &[Reach]| {
            let middle = run[run.len() / 2].at;
            (middle, run.iter().map(|r| (r.at.v() - middle.v()).norm()).fold(0.0, f64::max))
        };
        Self { spans: reaches.chunks(SPAN).map(span).collect(), reaches, from, to, river }
    }
}

/// The world as a local map reads it.
pub struct Guide<'a> {
    pub grid: &'a EquirectGrid,
    pub products: &'a Products,
    pub radius_km: f64,
    /// Whether ground below 0 m is sea.
    pub wet: bool,
    /// °C lost to a kilometre of height.
    pub lapse: f64,
    heights: Vec<f64>,
    noise: TerrainNoise,
    bends: [TerrainNoise; 2],
    pub courses: Vec<Course>,
    /// The courses that touch each world cell.
    near: HashMap<Cell, Vec<u32>>,
    /// Where rivers end inland, dry or in lakes.
    pub ends: Vec<UnitVec3>,
    /// How far the ground of each world cell starts above its height, m, once it is asked for.
    lifts: Vec<OnceLock<f64>>,
}

/// How hard the land's fall to the sea floor is taken where a coast is drawn, m.
fn shelved(e: f64) -> f64 {
    if e >= 0.0 { e } else { -(15.0 + 0.1 * -e).min(250.0) }
}

impl<'a> Guide<'a> {
    /// Read a generated world.
    ///
    /// # Errors
    /// If its ground is not made, or its grid is not one of latitude and longitude.
    pub fn read(products: &'a Products, grid: &'a AnyGrid, body: &BodyContext, seed: Seed) -> Result<Self, Error> {
        Self::read_within(products, grid, body, seed, None)
    }

    /// Read a generated world, tracing only river courses near `center` within `radius_km`.
    ///
    /// # Errors
    /// If its ground is not made, or its grid is not one of latitude and longitude.
    pub fn read_near(products: &'a Products, grid: &'a AnyGrid, body: &BodyContext, seed: Seed, center: UnitVec3, radius_km: f64) -> Result<Self, Error> {
        Self::read_within(products, grid, body, seed, Some((center, radius_km)))
    }

    fn read_within(products: &'a Products, grid: &'a AnyGrid, body: &BodyContext, seed: Seed, near: Option<(UnitVec3, f64)>) -> Result<Self, Error> {
        let need = |id: ProductId| products.get(id).and_then(|p| p.scalar()).ok_or(Error::MissingInput(id));
        let (elevation, _) = (need(ProductId::Elevation)?, need(ProductId::Relief)?);
        let grid = grid.as_equirect().ok_or_else(|| Error::Invalid("local maps need a grid of latitude and longitude".into()))?;
        let own = seed.child(b"local");
        let noise = |label: &[u8]| TerrainNoise::new(own.child(label).0);
        let mut guide = Self {
            grid,
            products,
            radius_km: body.exterior.radius_km,
            wet: body.interior.has_surface_liquid_water(),
            lapse: geoforge_climate::ClimateParams::default().lapse_rate(body),
            heights: elevation.values.iter().map(|&e| f64::from(e)).collect(),
            noise: noise(b"rough"),
            bends: [noise(b"bend-x"), noise(b"bend-y")],
            courses: Vec::new(),
            near: HashMap::new(),
            ends: Vec::new(),
            lifts: std::iter::repeat_with(OnceLock::new).take(elevation.values.len()).collect(),
        };
        if guide.wet {
            guide.heights.iter_mut().for_each(|h| *h = shelved(*h));
        }
        guide.run_rivers(near);
        Ok(guide)
    }

    /// A world cell's width, km.
    #[must_use]
    pub fn cell_km(&self) -> f64 {
        self.grid.lat_res_deg().to_radians() * self.radius_km
    }

    /// Cells across the world.
    fn round(&self) -> f64 {
        self.radius_km / self.cell_km()
    }

    /// `p` moved a little, the same way for all near it.
    #[must_use]
    pub fn bent(&self, p: UnitVec3) -> UnitVec3 {
        let (far, over) = (BENT * self.cell_km() / self.radius_km, self.round() / BENT_OVER);
        self.moved(p, far, over, BENT_OCTAVES)
    }

    fn moved(&self, p: UnitVec3, far: f64, freq: f64, octaves: u32) -> UnitVec3 {
        let [x, y] = [0, 1].map(|k| 2.0 * far * self.bends[k].fbm(p, freq, octaves));
        (p.v() + p.east() * x + p.north() * y).normalized().unwrap_or(p)
    }

    /// The four world cells about `p` and what each counts for.
    fn about(&self, p: UnitVec3) -> [(Cell, f64); 4] {
        let (x, y, fx, fy) = self.corner(p);
        [(0, 0, (1.0 - fx) * (1.0 - fy)), (1, 0, fx * (1.0 - fy)), (0, 1, (1.0 - fx) * fy), (1, 1, fx * fy)].map(|(dx, dy, w)| (self.wrapped(x + dx, y + dy), w))
    }

    /// The world cell whose middle lies north-west of `p`, and how far past it `p` is, in cells.
    fn corner(&self, p: UnitVec3) -> (i64, i64, f64, f64) {
        let p = p.to_lat_lon();
        let (x, y) = ((p.lon_deg + 180.0) / self.grid.lon_res_deg() - 0.5, (90.0 - p.lat_deg) / self.grid.lat_res_deg() - 0.5);
        (x.floor() as i64, y.floor() as i64, x - x.floor(), y - y.floor())
    }

    fn wrapped(&self, x: i64, y: i64) -> Cell {
        self.grid.cell(x.rem_euclid(i64::from(self.grid.width())) as u32, y.clamp(0, i64::from(self.grid.height()) - 1) as u32)
    }

    /// A stored map at `p`, evenly between the world's cells; `sea` cells count only at sea and
    /// land's on land, if `alike` is given.
    #[must_use]
    pub fn read_at(&self, id: ProductId, p: UnitVec3, alike: Option<bool>) -> Option<f64> {
        let values = &self.products.get(id)?.scalar()?.values;
        let fits = |c: Cell| alike.is_none_or(|sea| self.sea(c) == sea);
        let (sum, weight) = self.about(p).into_iter().filter(|(c, _)| fits(*c)).fold((0.0, 0.0), |(s, n), (c, w)| (s + w * f64::from(values[c as usize]), n + w));
        if weight > 1e-6 { Some(sum / weight) } else { Some(f64::from(values[self.grid.locate(p) as usize])) }
    }

    /// Whether world cell `c` is sea.
    #[must_use]
    pub fn sea(&self, c: Cell) -> bool {
        self.wet && self.heights[c as usize] < 0.0
    }

    /// The lie of the land at `p`: a smooth surface by the world's heights, m.
    #[must_use]
    pub fn lie(&self, p: UnitVec3) -> f64 {
        self.smooth(p, &|c| self.heights[c as usize])
    }

    /// What `of` says of the world's cells about `p`, without a crease between them.
    fn smooth(&self, p: UnitVec3, of: &dyn Fn(Cell) -> f64) -> f64 {
        let (x, y, fx, fy) = self.corner(p);
        let row = |dy: i64| eased([-1, 0, 1, 2].map(|dx| of(self.wrapped(x + dx, y + dy))), fx);
        eased([-1, 0, 1, 2].map(row), fy)
    }

    /// The relief at `p`: metres from valley floor to peak about it.
    #[must_use]
    pub fn relief(&self, p: UnitVec3) -> f64 {
        self.read_at(ProductId::Relief, self.bent(p), None).unwrap_or(0.0).max(0.0)
    }

    /// The ground's height at `p` before rain wears it down, m.
    #[must_use]
    pub fn height(&self, p: UnitVec3) -> f64 {
        self.raised(p, self.smooth(self.bent(p), &|c| self.lift(c)).max(0.0))
    }

    /// How far world cell `c`'s ground starts above its height, m, so that once its rivers have
    /// their valleys and rain has worn it, it stands at that height on the whole.
    fn lift(&self, c: Cell) -> f64 {
        *self.lifts[c as usize].get_or_init(|| {
            let (corner, step) = (self.grid.center(c).to_lat_lon(), 1.0 / f64::from(LOOKS));
            let along = |k: u32| (f64::from(k) + 0.5) * step - 0.5;
            let looks = (0..LOOKS * LOOKS).map(|k| UnitVec3::from_lat_lon(corner.lat_deg + along(k / LOOKS) * self.grid.lat_res_deg(), corner.lon_deg + along(k % LOOKS) * self.grid.lon_res_deg()));
            let most = MOST_LIFT * self.products.relief().map_or(0.0, |r| f64::from(r.values[c as usize]).max(0.0));
            // What is wanting as it is, and what the greatest lift would add.
            let (wanting, adds) = looks.filter(|&p| !self.at_sea(p)).fold((0.0, 0.0), |(wanting, adds), p| {
                let plain = self.raised(p, 0.0);
                (wanting + self.shore(p) + WORN * self.relief(p) - plain, adds + self.raised(p, most) - plain)
            });
            if adds > 0.0 { most * (wanting / adds).clamp(0.0, 1.0) } else { 0.0 }
        })
    }

    /// The ground's height at `p` before rain wears it down where it starts `lift` m above the lie of the land.
    fn raised(&self, p: UnitVec3, lift: f64) -> f64 {
        let relief = self.relief(p);
        let swell = self.radius_km / SWELL_KM;
        // Crests are sharper than valleys are where the land is rough.
        let round = self.noise.fbm(p, swell, OCTAVES);
        let sharp = 2.0 * self.noise.ridged(p, 0.7 * swell, OCTAVES) - 1.0;
        let crests = smoothstep(300.0, 1500.0, relief);
        let rough = ROUGH * relief * (1.5 * round * (1.0 - crests) + (0.6 * round + 0.7 * sharp) * crests);
        let shore = self.shore(p);
        if self.wet && shore < 0.0 {
            return shore;
        }
        let lie = shore + lift;
        let h = self.nearest(p).map_or(lie + rough, |(km, r)| {
            // A long slope to a river is as broken as it is high, and less the further off the
            // river is, to nothing where it is out of sight ([`Self::nearest`]).
            let sight = self.cell_km() * p.to_lat_lon().lat_deg.to_radians().cos();
            let broken = BROKEN * (1.0 - smoothstep(0.3 * sight, sight, km));
            let rough = rough * (1.0 + broken * (lie - r.bed_m).abs() / relief.max(1.0)).min(3.0);
            valley(lie, rough, (km, km * self.uneven(p)), &r)
        });
        if self.wet && h < SHORE_M { SHORE_M * ((h - SHORE_M) / (4.0 * SHORE_M)).exp() } else { h }
    }

    /// How much further than it is a river seems at `p`: its valley is here wide, there narrow.
    #[must_use]
    pub fn uneven(&self, p: UnitVec3) -> f64 {
        (UNEVEN * self.noise.fbm(p, self.radius_km / UNEVEN_KM, 4)).exp()
    }

    /// The lie of the land at `p` as its coast is drawn: below 0 m is sea.
    fn shore(&self, p: UnitVec3) -> f64 {
        let lie = self.lie(self.bent(p));
        let near = (-lie.abs() / RAGGED_M).exp();
        lie + if self.wet && near > 0.01 { RAGGED_M * near * self.noise.fbm(p, self.radius_km / RAGGED_KM, 5) } else { 0.0 }
    }

    /// The world cell whose country `p` is: its cells bent as its heights are, so no border runs straight.
    #[must_use]
    pub fn country(&self, p: UnitVec3) -> Cell {
        self.grid.locate(self.bent(p))
    }

    /// Whether `p` lies in the sea.
    #[must_use]
    pub fn at_sea(&self, p: UnitVec3) -> bool {
        self.wet && self.shore(p) < 0.0
    }

    /// Whether the sea is within a kilometre of `p`.
    #[must_use]
    pub fn by_sea(&self, p: UnitVec3) -> bool {
        (0..8).any(|k| self.at_sea(p.travel(45.0 * f64::from(k), 1.0 / self.radius_km)))
    }

    /// The nearest river to `p` within two world cells: how far off, km, and its reach there.
    #[must_use]
    pub fn nearest(&self, p: UnitVec3) -> Option<(f64, Reach)> {
        let near = self.near.get(&self.grid.locate(p))?;
        let mut best: Option<(f64, &Reach)> = None;
        for course in near.iter().map(|&k| &self.courses[k as usize]) {
            for (run, (middle, wide)) in course.reaches.chunks(SPAN).zip(&course.spans) {
                // Nothing in the span is nearer than its near edge.
                if best.is_some_and(|(far, _)| (middle.v() - p.v()).norm() - wide > far) {
                    continue;
                }
                for r in run {
                    let far = (r.at.v() - p.v()).norm();
                    if best.is_none_or(|(b, _)| far < b) {
                        best = Some((far, r));
                    }
                }
            }
        }
        best.map(|(far, r)| (2.0 * (far / 2.0).min(1.0).asin() * self.radius_km, *r))
    }

    /// The world cell whose lake `p` lies on, if it does, and the height of its water, m.
    #[must_use]
    pub fn lake(&self, p: UnitVec3) -> Option<f64> {
        let lakes = self.products.lakes()?;
        let p = self.bent(p);
        let on = self.about(p).into_iter().filter(|&(c, _)| lakes.owner_of(c).is_some());
        let share: f64 = on.clone().map(|(_, w)| w).sum();
        let ragged = 0.18 * self.noise.fbm(p, 4.0 * self.round(), 4);
        (share + ragged > 0.5).then(|| on.max_by(|a, b| a.1.total_cmp(&b.1)).and_then(|(c, _)| lakes.row_at(c)).map(|l| l.surface_elevation_m)).flatten()
    }

    // ------------------------------------------------------------ rivers

    /// Give every river (or those near `near`) its course and its bed, and note which cells each passes.
    fn run_rivers(&mut self, near: Option<(UnitVec3, f64)>) {
        let Some(rivers) = self.products.rivers() else { return };
        let count = rivers.nodes.rows.keys().next_back().map_or(0, |k| k.0 as usize + 1);
        let mut nodes = vec![None; count];
        rivers.nodes.rows.iter().for_each(|(k, n)| nodes[k.0 as usize] = Some((n.cell, n.discharge_m3_s)));
        let (mut down, mut feeds) = (vec![None; count], vec![0u32; count]);
        for e in &rivers.edges {
            down[e.from.0 as usize] = Some(e.to.0 as usize);
            feeds[e.to.0 as usize] += 1;
        }
        // Down each river in turn: its bed only falls.
        let mut bed: Vec<f64> = nodes.iter().map(|n| n.map_or(f64::INFINITY, |(c, _)| self.bed(c))).collect();
        let mut main: Vec<Option<usize>> = vec![None; count];
        let mut ready: Vec<usize> = (0..count).filter(|&k| nodes[k].is_some() && feeds[k] == 0).collect();
        let mut order = Vec::with_capacity(count);
        while let Some(k) = ready.pop() {
            order.push(k);
            let Some(to) = down[k] else { continue };
            bed[to] = bed[to].min(bed[k] - 0.01);
            let flow = |k: usize| nodes[k].map_or(0.0, |n| n.1);
            if main[to].is_none_or(|m| flow(k) > flow(m)) {
                main[to] = Some(k);
            }
            feeds[to] -= 1;
            if feeds[to] == 0 {
                ready.push(to);
            }
        }
        // A river keeps its name down to where a greater one takes its water.
        let mut stem: Vec<usize> = (0..count).collect();
        for &k in order.iter().rev() {
            if let Some(to) = down[k].filter(|&to| main[to] == Some(k)) {
                stem[k] = stem[to];
            }
        }
        let river = |k: usize| nodes[stem[k]].map_or(0, |n| n.0);
        // Each node's place, its corner cut, and cut again: a river does not turn as cells do.
        let mut spots: Vec<Option<UnitVec3>> = nodes.iter().map(|n| n.map(|(c, _)| self.grid.center(c))).collect();
        for _ in 0..CUTS {
            let at = |k: usize| spots[k];
            let eased = |k: usize| -> Option<UnitVec3> {
                let here = at(k)?;
                let (Some(up), Some(on)) = (main[k].and_then(at), down[k].and_then(at)) else { return Some(here) };
                (here.v() + (up.v() + on.v() - here.v() * 2.0) * CUTS_CORNERS).normalized()
            };
            spots = (0..count).map(eased).collect();
        }
        let cut = |k: usize| spots[k];
        let reach_rad = near.map(|(_, km)| km / self.radius_km + 3.0 * self.grid.spacing_rad());
        let in_range = |c: Cell| near.zip(reach_rad).is_none_or(|((center, _), rad)| self.grid.center(c).angle_to(center) <= rad);
        for k in 0..count {
            let Some((from, flow)) = nodes[k] else { continue };
            let Some(next) = down[k] else {
                if !self.sea(from) && in_range(from) {
                    self.ends.push(self.grid.center(from));
                }
                continue;
            };
            let Some((to, after)) = nodes[next] else { continue };
            if !(in_range(from) || in_range(to)) {
                continue;
            }
            let (Some(here), Some(there)) = (cut(k), cut(next)) else { continue };
            let ends = [main[k].and_then(cut).unwrap_or(here), here, there, down[next].and_then(cut).unwrap_or(there)];
            // Where the land dips under the sea on its way the river ends, and goes on beyond
            // if it is bound for land.
            let reaches = self.course(ends, (bed[k], bed[next]), (flow, after));
            let ashore = |r: &Reach| !self.wet || self.shore(r.at) >= 0.0;
            let runs: Vec<Vec<Reach>> = reaches.chunk_by(|a, b| ashore(a) == ashore(b)).filter(|run| ashore(&run[0])).take(if self.sea(to) { 1 } else { usize::MAX }).map(<[Reach]>::to_vec).collect();
            runs.into_iter().for_each(|reaches| self.pass(Course::new(reaches, from, to, river(k))));
        }
    }

    /// Where a river through world cell `c` would run by itself, m.
    fn bed(&self, c: Cell) -> f64 {
        if let Some(lake) = self.products.lakes().and_then(|l| l.row_at(c)) {
            return lake.surface_elevation_m;
        }
        if self.sea(c) {
            return 0.0;
        }
        let relief = self.products.relief().map_or(0.0, |r| f64::from(r.values[c as usize]));
        let sunk = self.heights[c as usize] - SUNK * relief;
        if self.wet { sunk.max(LEAST_BED_M) } else { sunk }
    }

    /// The way from the second of four places to the third, bending on as it came and will go.
    fn course(&self, [before, from, to, past]: [UnitVec3; 4], bed: (f64, f64), flow: (f64, f64)) -> Vec<Reach> {
        let long = from.angle_to(to);
        (0..=STEPS)
            .map(|k| {
                let t = k as f64 / STEPS as f64;
                let part = |of: fn(UnitVec3) -> f64| cubic([before, from, to, past].map(of), t);
                let mut at = geoforge_core::geom::Vec3::new(part(|p| p.x), part(|p| p.y), part(|p| p.z)).normalized().unwrap_or(from);
                // It strays most midway and comes to the cells' middles, where its towns stand.
                let free = (std::f64::consts::PI * t).sin().powi(2);
                for (far, often) in STRAYS {
                    at = self.moved(at, far * free * long, often / long, 2);
                }
                Reach { at, bed_m: bed.0 + (bed.1 - bed.0) * t, flow_m3_s: flow.0 + (flow.1 - flow.0) * t }
            })
            .collect()
    }

    /// Note a course by the cells within two of it.
    fn pass(&mut self, course: Course) {
        let k = self.courses.len() as u32;
        let cells: std::collections::BTreeSet<Cell> = course
            .reaches
            .iter()
            .step_by(8)
            .flat_map(|r| {
                let (x, y) = self.grid.xy(self.grid.locate(r.at));
                (-1..=1).flat_map(move |dy| (-1..=1).map(move |dx| (i64::from(x) + dx, i64::from(y) + dy)))
            })
            .map(|(x, y)| self.wrapped(x, y))
            .collect();
        for c in cells {
            self.near.entry(c).or_default().push(k);
        }
        self.courses.push(course);
    }
}

/// The ground's height where the land lies at `lie` and is rough by `rough`, m, as the valley of
/// a river leaves it, `km` off, and as far as the valley counts it.
fn valley(lie: f64, rough: f64, (km, counts): (f64, f64), r: &Reach) -> f64 {
    let floor = FLOOR_KM * r.flow_m3_s.max(1.0).sqrt();
    let reach = floor + SIDES_KM;
    let above = lie - r.bed_m;
    let sides = if above >= 0.0 {
        above * smoothstep(0.5 * floor, reach, counts)
    } else {
        // Land lower than the river beside it is raised to it.
        above * smoothstep(floor, 1.4 * reach, km)
    };
    let h = r.bed_m + sides + rough * smoothstep(0.3 * floor, floor + 1.5, km);
    // Its banks stand no lower than it for a way.
    let past = (km - floor - 2.0).max(0.0);
    h.max(r.bed_m - past * (4.0 + 10.0 * past))
}

/// Between the middle two of four even steps, `t` of the way, by them rather than through them.
fn eased(at: [f64; 4], t: f64) -> f64 {
    let [a, b, c, d] = at;
    let by = ((1.0 - t).powi(3) * a + (3.0 * t.powi(3) - 6.0 * t * t + 4.0) * b + (3.0 * (t + t * t - t.powi(3)) + 1.0) * c + t.powi(3) * d) / 6.0;
    cubic(at, t) * (1.0 - EASED) + by * EASED
}

/// Between the middle two of four even steps, `t` of the way, smoothly (Catmull and Rom).
fn cubic([a, b, c, d]: [f64; 4], t: f64) -> f64 {
    b + 0.5 * t * (c - a + t * (2.0 * a - 5.0 * b + 4.0 * c - d + t * (3.0 * (b - c) + d - a)))
}
