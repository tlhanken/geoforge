//! A layer's settings as a world keeps them, read by a build that may have others.

use serde_json::Value;

/// `set` laid over `own`: what `set` does not say is as in `own`.
#[must_use]
pub fn over(own: &Value, set: &Value) -> Value {
    let (Value::Object(own), Value::Object(set)) = (own, set) else { return set.clone() };
    let mut out = own.clone();
    for (name, v) in set {
        let v = own.get(name).map_or_else(|| v.clone(), |o| over(o, v));
        out.insert(name.clone(), v);
    }
    Value::Object(out)
}

/// What to tell of a layer's settings: those `stored` that are not `used`, because this build
/// has none of that name, and those used that are not this build's `own`.
#[must_use]
pub fn notes(stored: &Value, used: &Value, own: &Value) -> Vec<String> {
    let (mut unknown, mut other) = (Vec::new(), Vec::new());
    compare(("", stored), (used, own), &mut unknown, &mut other);
    let mut out = Vec::new();
    if !unknown.is_empty() {
        out.push(format!("settings this build does not have, left out: {}", unknown.join(", ")));
    }
    if !other.is_empty() {
        out.push(format!("settings kept from world.toml: {}", other.join(", ")));
    }
    out
}

fn compare((at, stored): (&str, &Value), (used, own): (&Value, &Value), unknown: &mut Vec<String>, other: &mut Vec<String>) {
    let (Value::Object(s), Value::Object(u)) = (stored, used) else {
        if used != own {
            other.push(match used {
                Value::Array(_) | Value::Object(_) => at.to_string(),
                _ => format!("{at} {used} (this build's own is {own})"),
            });
        }
        return;
    };
    for (name, v) in s {
        let at = if at.is_empty() { name.clone() } else { format!("{at}.{name}") };
        match u.get(name) {
            Some(used) => compare((&at, v), (used, own.get(name).unwrap_or(&Value::Null)), unknown, other),
            None => unknown.push(at),
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::registry::Implementation;
    use serde_json::json;

    /// Settings an older build wrote are read: a choice's new part is this build's own, what it
    /// no longer has is named, and so is what differs; nonsense is refused by its name.
    #[test]
    #[cfg_attr(any(), bloomery("PIPELINE-GENERATION-RUNS-009"))]
    fn an_older_builds_settings_are_read() {
        let i = Implementation::Tectonics;
        let own = i.resolve_params(None).unwrap();
        let old = json!({ "crust": { "mode": "embedded", "target_fraction": 0.38, "oceanic_plate_share": 0.3 } });
        let used = i.resolve_params(Some(&old)).unwrap();
        assert_eq!((&used["crust"]["target_fraction"], &used["crust"]["oceanic_area_share"]), (&json!(0.38), &own["crust"]["oceanic_area_share"]));
        let told = notes(&old, &used, &own);
        assert_eq!(told.len(), 2, "{told:?}");
        assert!(told[0].ends_with("left out: crust.oceanic_plate_share"), "{told:?}");
        assert!(told[1].ends_with(&format!("crust.target_fraction 0.38 (this build's own is {})", own["crust"]["target_fraction"])), "{told:?}");
        assert!(notes(&i.default_params(), &own, &own).is_empty(), "a new world's settings say nothing");
        let wrong = i.resolve_params(Some(&json!({ "crust": { "mode": "embedded", "target_fraction": "lots" } }))).unwrap_err().to_string();
        assert!(wrong.contains(i.name()) && wrong.contains("lots"), "{wrong}");
    }
}
