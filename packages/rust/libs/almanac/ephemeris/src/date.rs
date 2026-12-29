//! Dates as people type and read them: a year and a day of it, in the world's own days or in
//! Earth's, both counted from the present, or, in the Solar System, the real date.

use crate::{Error, Result, real_date};
use geoforge_body::{BodyContext, SolarSystem};
use geoforge_physics::time::{Clock, Instant, Span};
use serde::Serialize;
use std::str::FromStr;

/// The most days, and years, from the present a date may be.
const FURTHEST: i64 = 10_000_000;
/// Earth's years as they are counted from the present, days.
const EARTH_YEAR_DAYS: f64 = 365.25;

/// A year (0 the present one), a day of it (from 1) and how many days it has.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize)]
pub struct YearDay {
    pub year: i64,
    pub day: i64,
    pub days: i64,
}

/// A moment's date, told every way there is.
#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct Dated {
    /// Earth days from the present.
    pub day: f64,
    pub local: YearDay,
    pub earth: YearDay,
    /// "2026-03-20 14:46 UTC", in the Solar System.
    pub real: Option<String>,
    /// How long the local day is, hours; `None` on a world locked to its star.
    pub local_day_h: Option<f64>,
}

/// A date asked for: `90` (Earth days from the present), `local:0:65` or `earth:0:91` (a year
/// and a day of it), or `real:2026-06-18`.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum On {
    Day(f64),
    Local(i64, i64),
    Earth(i64, i64),
    Real(i64, i64, i64),
}

impl FromStr for On {
    type Err = Error;

    fn from_str(s: &str) -> Result<Self> {
        let no = || Error::Invalid(format!("{s} is no date: give a year and a day, such as local:0:65, earth:0:91 or real:2026-06-18"));
        let near = |n: &str| n.trim().parse::<i64>().ok().filter(|n| n.abs() <= FURTHEST).ok_or_else(no);
        let parts: Vec<&str> = s.split(':').collect();
        match parts[..] {
            ["local", year, day] => Ok(Self::Local(near(year)?, near(day)?)),
            ["earth", year, day] => Ok(Self::Earth(near(year)?, near(day)?)),
            ["real", date] => {
                let [year, month, day] = date.split('-').map(near).collect::<Result<Vec<_>>>()?.try_into().map_err(|_| no())?;
                Ok(Self::Real(year, month, day))
            }
            [day] => day.parse::<f64>().ok().filter(|d| d.is_finite()).map(Self::Day).ok_or_else(no),
            _ => Err(no()),
        }
    }
}

/// How a world's dates are counted.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Reckoning {
    clock: Clock,
    /// The Julian date (TT) of the present, in the Solar System.
    present: Option<f64>,
}

/// The clock Earth's days and years are counted on.
fn earth() -> Clock {
    Clock::new(Some(Span::from_earth_days(1.0)), Span::from_earth_days(EARTH_YEAR_DAYS))
}

/// The day of its year that `t` falls in, on `clock`.
fn year_day(clock: &Clock, t: Instant) -> YearDay {
    let k = clock.day_count(t).0;
    let year = clock.year_of_day(k);
    let [first, next] = [year, year + 1].map(|y| clock.first_day_from(clock.year_start(y)));
    YearDay { year, day: k - first + 1, days: next - first }
}

/// When day `day` (from 1) of year `year` begins on `clock`.
fn begins(clock: &Clock, year: i64, day: i64) -> f64 {
    clock.day_start(clock.first_day_from(clock.year_start(year)) + day - 1).earth_days()
}

impl Reckoning {
    /// How dates are counted on `body` of `system`.
    #[must_use]
    pub fn of(body: &BodyContext, system: Option<&SolarSystem>) -> Self {
        Self { clock: Clock::of_body(body), present: system.and_then(|s| s.root.present_jd_tt) }
    }

    /// The date `day` Earth days from the present.
    #[must_use]
    pub fn date(&self, day: f64) -> Dated {
        let t = Instant::from_earth_days(day);
        Dated { day, local: year_day(&self.clock, t), earth: year_day(&earth(), t), real: real_date(self.present, day), local_day_h: self.clock.day.map(Span::hours) }
    }

    /// The moment the date `on` begins, Earth days from the present.
    ///
    /// # Errors
    /// If it is no date of this world's, or too far off.
    pub fn day(&self, on: On) -> Result<f64> {
        let day = match on {
            On::Day(d) => d,
            On::Local(year, day) => begins(&self.clock, year, day),
            On::Earth(year, day) => begins(&earth(), year, day),
            On::Real(year, month, day) => self.real(year, month, day)?,
        };
        if day.abs() > FURTHEST as f64 {
            return Err(Error::Invalid(format!("that is {:.0} million days off: give a date within {} million", day.abs() / 1e6, FURTHEST / 1_000_000)));
        }
        Ok(day)
    }

    /// When the real date begins at Greenwich.
    fn real(&self, year: i64, month: i64, day: i64) -> Result<f64> {
        let present = self.present.ok_or_else(|| Error::Invalid("only the Solar System keeps real dates: give a year and a day".into()))?;
        let at = crate::utc_midnight(year, month, day) - present;
        // A day its month does not have reads back as another.
        let written = format!("{year}-{month:02}-{day:02} ");
        if !real_date(self.present, at).is_some_and(|d| d.starts_with(&written)) {
            return Err(Error::Invalid(format!("there is no {}", written.trim_end())));
        }
        Ok(at)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use geoforge_body::Archetype;
    use geoforge_core::key::Key;

    /// Days of 33.5 h in a year of 400 Earth days: 286.57 of them.
    fn slow() -> Reckoning {
        Reckoning { clock: Clock::new(Some(Span::from_hours(33.5)), Span::from_earth_days(400.0)), present: None }
    }

    fn on(s: &str) -> On {
        s.parse().unwrap()
    }

    #[test]
    #[cfg_attr(any(), bloomery("ALMANAC-EPHEMERIS-ORBITS-009"))]
    fn a_moment_is_told_in_local_and_earth_days() {
        let r = slow();
        let now = r.date(0.0);
        assert_eq!((now.local, now.earth), (YearDay { year: 0, day: 1, days: 287 }, YearDay { year: 0, day: 1, days: 366 }));
        assert_eq!((now.real, now.local_day_h), (None, Some(33.5)));
        // 90 Earth days are 64.5 local ones.
        let later = r.date(90.0);
        assert_eq!((later.local.day, later.earth.day), (65, 91));
        let before = r.date(-0.5);
        assert_eq!((before.local.year, before.local.day), (-1, before.local.days));
        assert_eq!((before.earth.year, before.earth.day), (-1, before.earth.days));
        // A world locked to its star counts Earth days in its own years.
        let locked = Reckoning { clock: Clock::new(None, Span::from_earth_days(11.2)), present: None }.date(12.0);
        assert_eq!((locked.local.year, locked.local.day, locked.local_day_h), (1, 1, None));
    }

    #[test]
    #[cfg_attr(any(), bloomery("ALMANAC-EPHEMERIS-ORBITS-010"))]
    fn a_date_read_back_is_the_one_given() {
        let r = slow();
        for year in [-3, -1, 0, 1, 2, 57] {
            for (text, clock) in [("local", 0), ("earth", 1)] {
                let of = |d: &Dated| if clock == 0 { d.local } else { d.earth };
                let days = of(&r.date(r.day(on(&format!("{text}:{year}:1"))).unwrap())).days;
                for day in [1, 2, 100, days] {
                    let at = r.day(on(&format!("{text}:{year}:{day}"))).unwrap();
                    assert_eq!(of(&r.date(at)), YearDay { year, day, days }, "{text} {year} {day}");
                }
                // Past the year's end it runs on, and before its start back.
                let after = of(&r.date(r.day(on(&format!("{text}:{year}:{}", days + 1))).unwrap()));
                assert_eq!((after.year, after.day), (year + 1, 1), "{text}");
                let before = of(&r.date(r.day(on(&format!("{text}:{year}:0"))).unwrap()));
                assert_eq!((before.year, before.day), (year - 1, before.days), "{text}");
            }
        }
        assert_eq!(r.day(on("12.5")).unwrap(), 12.5);
    }

    #[test]
    #[cfg_attr(any(), bloomery("ALMANAC-EPHEMERIS-ORBITS-009"))]
    #[cfg_attr(any(), bloomery("ALMANAC-EPHEMERIS-ORBITS-010"))]
    fn the_solar_system_keeps_real_dates() {
        // The present is the March equinox of 2026.
        let r = Reckoning { present: Some(2_461_120.115), ..Reckoning::of(&Archetype::Earth.context(Key(1), "Earth"), None) };
        assert!(r.date(0.0).real.unwrap().starts_with("2026-03-20"));
        for date in ["2026-06-18", "2024-02-29", "1999-12-31", "1582-10-15", "1582-10-04", "1066-10-14"] {
            let d = r.date(r.day(on(&format!("real:{date}"))).unwrap());
            assert_eq!(d.real.unwrap(), format!("{date} 00:00 UTC"));
        }
        assert!((r.day(on("real:2026-06-18")).unwrap() - 89.385).abs() < 0.01);
    }

    #[test]
    #[cfg_attr(any(), bloomery("ALMANAC-EPHEMERIS-ORBITS-011"))]
    fn what_is_no_date_is_refused() {
        for bad in ["", "soon", "inf", "local:1", "local:x:3", "local:1:2:3", "mars:1:2", "local:99999999999:1", "real:2026-06", "real:--"] {
            let e = bad.parse::<On>().unwrap_err().to_string();
            assert!(e.contains("no date"), "{bad}: {e}");
        }
        let solar = Reckoning { present: Some(2_461_120.115), ..slow() };
        assert!(solar.day(on("real:2026-02-30")).unwrap_err().to_string().contains("there is no 2026-02-30"));
        assert!(slow().day(on("real:2026-06-18")).unwrap_err().to_string().contains("Solar System"));
        assert!(slow().day(on("earth:9000000:1")).unwrap_err().to_string().contains("million"));
    }
}
