//! Cultures: a people that has spread far does not stay one. Each new country far enough from
//! where a culture began, by the toil of getting there and by how unlike it is, begins
//! another, whose mother is the culture its founders left. So they make families, one a
//! homeland, whose borders run along deserts, ranges and seas.

use crate::kinds::Kind;
use crate::spread::{Country, Land, Settled, Start};
use geoforge_core::geom::UnitVec3;
use geoforge_core::grid::Cell;
use geoforge_core::key::Key;
use geoforge_core::seed::{Seed, unit};
use geoforge_core::shapes::{Field, Partition, Table};
use geoforge_names::{Naming, Style};
use geoforge_products::surface::{Culture, Descent, Living};
use rayon::prelude::*;
use std::cmp::Ordering;
use std::collections::BinaryHeap;

/// How much farther a clear difference of country (8 °C, desert to farmland) sets people apart, km.
const UNLIKE_KM: f64 = 700.0;
/// Relief that sets people apart twice as much as level ground, m.
const HILLS_M: f64 = 600.0;
/// How far a border winds where no range or shore draws it: the power that luck in the going
/// counts by.
const WINDS: f64 = 3.0;
/// How old a painted culture is until its row says otherwise, years.
const PAINTED_YR: f64 = 1000.0;
/// How many times wider herders' and hunters' cultures reach than farmers'.
const HERDERS_RANGE: f64 = 1.5;
const HUNTERS_RANGE: f64 = 2.0;
/// Land under this holds no culture of its own if one of the same family lies in reach, km².
const LEAST_KM2: f64 = 40_000.0;

/// Forebears that are less than this of a culture's are not told of.
const FEW: f64 = 0.01;

/// The peoples of a world as they began, and how they part.
pub struct Peoples {
    pub starts: Vec<Start>,
    /// What the first culture of each is called, where it was said.
    pub names: Vec<Option<String>>,
    /// The kind of each, where it is not human.
    pub kinds: Vec<Option<Kind>>,
    /// How the names of each sound, and its daughters' much alike.
    pub styles: Vec<Style>,
    /// How far a culture reaches from its hearth, km.
    pub breadth_km: f64,
    /// What people can do reaches the newest land less by this share.
    pub lag: f64,
}

/// The way between two neighbouring cells by how far it sets people apart, km.
struct Ways<'a> {
    land: &'a Land<'a>,
    toil: Vec<f32>,
}

impl<'a> Ways<'a> {
    fn new(land: &'a Land<'a>) -> Self {
        let toil = (0..land.grid.len()).map(|c| if land.sea[c] { 1.0 } else { (1.0 + f64::from(land.relief_m[c]) / HILLS_M) * land.going[c].powf(-WINDS) } as f32).collect();
        Self { land, toil }
    }

    fn apart(&self, a: Cell, b: Cell) -> f64 {
        let (i, j, l) = (a as usize, b as usize, self.land);
        let km = l.grid.center(a).angle_to(l.grid.center(b)) * l.radius_km;
        let unlike = if l.sea[i] || l.sea[j] { 0.0 } else { apart(&l.country[i], &l.country[j]) };
        km * f64::from(self.toil[i] + self.toil[j]) / 2.0 + UNLIKE_KM * unlike
    }
}

fn apart(a: &Country, b: &Country) -> f64 {
    a.iter().zip(b).map(|(x, y)| f64::from(x - y).powi(2)).sum::<f64>().sqrt()
}

struct Reach(f64, Cell);
impl PartialEq for Reach {
    fn eq(&self, o: &Self) -> bool {
        self.cmp(o) == Ordering::Equal
    }
}
impl Eq for Reach {}
impl PartialOrd for Reach {
    fn partial_cmp(&self, o: &Self) -> Option<Ordering> {
        Some(self.cmp(o))
    }
}
impl Ord for Reach {
    fn cmp(&self, o: &Self) -> Ordering {
        o.0.total_cmp(&self.0).then_with(|| o.1.cmp(&self.1))
    }
}

/// Where a culture began, and the one it came from, by their places in the list.
struct Hearth {
    cell: Cell,
    people: u16,
    mother: Option<usize>,
}

/// A culture's key, by where it began, so it keeps it while others come and go.
fn key(h: &Hearth) -> Key {
    Key(u64::from(h.cell) + 1)
}

/// The settled land shared out: each cell to the nearest hearth of its own people.
struct Shares<'a> {
    ways: Ways<'a>,
    people: &'a [Option<u16>],
    near: Vec<f64>,
    owner: Vec<Option<usize>>,
    hearths: Vec<Hearth>,
    /// How far each cell is from the hearth begun now; endless until it is reached.
    way: Vec<f64>,
}

impl Shares<'_> {
    /// A hearth at `h.cell` takes the cells of its people within `reach` that are nearer to it
    /// than to any other. It is reached through other peoples' land, as pockets are.
    fn begin(&mut self, h: Hearth, reach: f64) {
        let i = self.hearths.len();
        let grid = self.ways.land.grid;
        let mut reached = vec![h.cell];
        self.way[h.cell as usize] = 0.0;
        let mut heap = BinaryHeap::from([Reach(0.0, h.cell)]);
        while let Some(Reach(d, c)) = heap.pop() {
            if d > self.way[c as usize] {
                continue;
            }
            let own = self.people[c as usize] == Some(h.people);
            if own && d >= self.near[c as usize] {
                continue;
            }
            if own {
                self.near[c as usize] = d;
                self.owner[c as usize] = Some(i);
            }
            for n in grid.neighbors(c).iter() {
                let next = d + self.ways.apart(c, n);
                if next <= reach && next < self.way[n as usize] {
                    self.way[n as usize] = next;
                    reached.push(n);
                    heap.push(Reach(next, n));
                }
            }
        }
        reached.into_iter().for_each(|c| self.way[c as usize] = f64::INFINITY);
        self.hearths.push(h);
    }
}

/// Share the settled land among cultures.
#[must_use]
pub fn cultures(land: &Land<'_>, settled: &Settled, peoples: &Peoples, seed: Seed) -> Partition<Culture> {
    let n = land.grid.len();
    let mut order: Vec<usize> = (0..n).filter(|&c| settled.people[c].is_some()).collect();
    order.sort_by(|&a, &b| settled.years[b].total_cmp(&settled.years[a]).then(a.cmp(&b)));
    let mut shares = Shares { ways: Ways::new(land), people: &settled.people, near: vec![f64::INFINITY; n], owner: vec![None; n], hearths: Vec::new(), way: vec![f64::INFINITY; n] };
    for c in order {
        if shares.near[c].is_finite() {
            continue;
        }
        // Some cultures are wide and some narrow.
        let people = settled.people[c].unwrap_or_default();
        let ranges = match peoples.starts[usize::from(people)].living {
            Living::Farming => 1.0,
            Living::Herding => HERDERS_RANGE,
            Living::Hunting => HUNTERS_RANGE,
        };
        let reach = ranges * peoples.breadth_km * (0.6 + 0.8 * unit(seed.child_u64(b"breadth", c as u64)));
        // Where others have since taken the way they came, they come of their people's first.
        let mother = mother_of(settled, &shares.owner, c).or_else(|| shares.hearths.iter().position(|h| h.people == people));
        shares.begin(Hearth { cell: c as Cell, people, mother }, reach);
    }
    let Shares { owner, hearths, .. } = shares;
    let owner = absorb(land, owner, &hearths);
    rows(land, settled, peoples, owner, &hearths, seed)
}

/// The culture whose land people of `c` last left, back along their way.
fn mother_of(settled: &Settled, owner: &[Option<usize>], c: usize) -> Option<usize> {
    let mut at = c;
    for _ in 0..settled.from.len() {
        let from = settled.from[at] as usize;
        if from == at {
            return None;
        }
        if settled.people[from] == settled.people[c] && owner[from].is_some() {
            return owner[from];
        }
        at = from;
    }
    None
}

/// Give what cultures too small to be one hold to their mothers, or to those's.
fn absorb(land: &Land<'_>, mut owner: Vec<Option<usize>>, hearths: &[Hearth]) -> Vec<Option<usize>> {
    let mut area = vec![0.0; hearths.len()];
    for (c, o) in owner.iter().enumerate() {
        if let Some(o) = o {
            area[*o] += land.grid.area_sr(c as Cell) * land.radius_km.powi(2);
        }
    }
    // A mother began before her daughters, so the last come first.
    let mut into: Vec<usize> = (0..hearths.len()).collect();
    for i in (0..hearths.len()).rev() {
        if area[i] < LEAST_KM2
            && let Some(m) = hearths[i].mother
        {
            into[i] = m;
            area[m] += area[i];
        }
    }
    for i in 0..into.len() {
        into[i] = into[into[i]];
    }
    for o in owner.iter_mut().flatten() {
        *o = into[*o];
    }
    owner
}

/// The cultures' names, colours and pasts, for those that hold land.
fn rows(land: &Land<'_>, settled: &Settled, peoples: &Peoples, owner: Vec<Option<usize>>, hearths: &[Hearth], seed: Seed) -> Partition<Culture> {
    let holds: std::collections::BTreeSet<usize> = owner.iter().flatten().copied().collect();
    let mut tongues: Vec<Style> = Vec::new();
    let mut names: Vec<String> = Vec::new();
    let mut table: Table<Culture> = Table::default();
    let descents = descents(land, settled, &owner, hearths.len(), peoples.starts.len());
    for (i, h) in hearths.iter().enumerate() {
        let own = seed.child_u64(b"culture", i as u64);
        let people = usize::from(h.people);
        let tongue = h.mother.map_or_else(|| peoples.styles[people].clone(), |m| tongues[m].daughter(own.child(b"namer").0));
        let first = h.mother.is_none();
        let name = peoples.names[people].clone().filter(|_| first).unwrap_or_else(|| {
            let another = |k| tongue.name(Naming::People, own.child_u64(b"name", k).0);
            (0..50).map(another).find(|n| !names.contains(n)).unwrap_or_else(|| another(0))
        });
        names.push(name);
        let namer = tongue.to_string();
        tongues.push(tongue);
        if !holds.contains(&i) {
            continue;
        }
        let family = hearths.iter().position(|f| f.people == h.people).unwrap_or(i);
        // The nearest forebear that still holds land.
        let mother = std::iter::successors(h.mother, |&m| hearths[m].mother).find(|m| holds.contains(m));
        table.rows.insert(
            key(h),
            Culture {
                name: names[i].clone(),
                family: names[family].clone(),
                color: colour(people, peoples.starts.len(), own, first),
                mother: mother.map(|m| key(&hearths[m])),
                hearth: land.grid.center(h.cell),
                years: settled.years[h.cell as usize].round(),
                technology: 1.0 + (peoples.starts[people].technology - 1.0) * (1.0 - peoples.lag * (1.0 - crate::filled(settled.years[h.cell as usize]))),
                living: peoples.starts[people].living,
                kind: peoples.kinds[people].as_ref().map(|k| k.id.clone()),
                way: peoples.kinds[people].as_ref().and_then(|k| k.way.clone()),
                descent: Vec::new(),
                namer,
            },
        );
    }
    // Of peoples whose land others have taken there are forebears and no culture.
    let mut families: Vec<Option<String>> = vec![None; peoples.starts.len()];
    for (h, name) in hearths.iter().zip(&names) {
        families[usize::from(h.people)].get_or_insert_with(|| name.clone());
    }
    for (p, family) in families.iter_mut().enumerate() {
        family.get_or_insert_with(|| peoples.names[p].clone().unwrap_or_else(|| peoples.styles[p].name(Naming::People, seed.child_u64(b"gone", p as u64).0)));
    }
    for (i, of) in descents.into_iter().enumerate().filter(|(_, of)| of.len() > 1) {
        if let Some(row) = table.rows.get_mut(&key(&hearths[i])) {
            row.descent = of.into_iter().filter_map(|(p, share)| Some(Descent { family: families[p].clone()?, hearth: land.grid.center(peoples.starts[p].cell), share })).collect();
        }
    }
    let owner = owner.into_iter().map(|o| o.map_or(0, |i| hearths[i].cell + 1)).collect();
    Partition { owner: Field::from_values(land.grid.spec(), owner), table }
}

/// The peoples that those of each hearth descend from, by their places in the list of starts.
fn descents(land: &Land<'_>, settled: &Settled, owner: &[Option<usize>], hearths: usize, starts: usize) -> Vec<Vec<(usize, f64)>> {
    let of = |start: usize| {
        let mut sums = vec![(0.0, 0.0); hearths];
        for ((c, o), share) in owner.iter().enumerate().zip(settled.descent(start as u16)) {
            if let Some(o) = o {
                let area = land.grid.area_sr(c as Cell);
                sums[*o].0 += area * f64::from(share);
                sums[*o].1 += area;
            }
        }
        sums.into_iter().map(|(sum, area)| if area > 0.0 { sum / area } else { 0.0 }).collect::<Vec<f64>>()
    };
    let all: Vec<Vec<f64>> = (0..starts).into_par_iter().map(of).collect();
    let mut out = Vec::with_capacity(hearths);
    for h in 0..hearths {
        let mut some: Vec<(usize, f64)> = all.iter().map(|s| s[h]).enumerate().filter(|s| s.1 >= FEW).collect();
        some.sort_by(|a, b| b.1.total_cmp(&a.1).then(a.0.cmp(&b.0)));
        let told: f64 = some.iter().map(|s| s.1).sum();
        some.iter_mut().for_each(|s| s.1 = (100.0 * s.1 / told).round() / 100.0);
        out.push(some);
    }
    out
}

/// A hue for each family, and a shade of it for each culture.
fn colour(family: usize, families: usize, seed: Seed, first: bool) -> [u8; 3] {
    let shade = |label: &[u8], spread: f64| if first { 0.0 } else { spread * (2.0 * unit(seed.child(label)) - 1.0) };
    let hue = family as f64 / families.max(1) as f64 + shade(b"hue", 0.3 / families.max(1) as f64);
    let (light, strong) = (0.55 + shade(b"light", 0.2), 0.5 + shade(b"strong", 0.2));
    let reach = strong * light.min(1.0 - light);
    [0.0, 8.0, 4.0].map(|n: f64| {
        let k = (n + 12.0 * hue).rem_euclid(12.0);
        (255.0 * (light - reach * (k - 3.0).min(9.0 - k).clamp(-1.0, 1.0))).round() as u8
    })
}

/// A culture painted where none was: a family of its own, for the pipeline to give its row.
#[must_use]
pub fn painted(hearth: UnitVec3, seed: Seed) -> Culture {
    let style = crate::namers::dealt(&[], 1, seed.child(b"namer")).map_or_else(|_| Style::invented(seed.0), |mut s| s.remove(0));
    let name = style.name(Naming::People, seed.child(b"name").0);
    Culture {
        family: name.clone(),
        name,
        color: colour(0, 1, seed, false),
        mother: None,
        hearth,
        years: PAINTED_YR,
        technology: 3.0,
        living: Living::Farming,
        kind: None,
        way: None,
        descent: Vec::new(),
        namer: style.to_string(),
    }
}
