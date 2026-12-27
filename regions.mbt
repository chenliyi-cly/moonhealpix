///|
/// Longitude interval is [west, west + width), wrapping at 2*pi.
/// Latitude interval is closed. width=0 is empty, width=2*pi is full longitude.
pub struct LonLatBox {
  west : Double
  priv radian_bounds : (Double, Double)
  priv longitude_bounds : (Double, Double, Double)?
  priv latitude_bounds : (Double, Double)?
  width : Double
  south : Double
  north : Double
}

///|
// Use the nearer representation of the seam for comparison, not the
// [0,turn) coordinate used for scanning rings. Adding a turn to a tiny
// negative offset can map many distinct inputs to a single Double.
fn box_phase(value : Double, period : Double) -> Double {
  let half = period / 2.0
  let p = principal_phase(angle_remainder(value, period), half)
  if p == -half {
    half
  } else {
    p
  }
}

///|
// Form the same endpoint as a caller passing west + width to the point
// constructor. Taking even a signed remainder first changes its rounding
// for ordinary multi-turn inputs. If addition distorts the requested
// width beyond a few ulps of one turn, reduce before adding instead.
fn wrapped_east(west : Double, width : Double, period : Double) -> Double {
  let end = west + width
  let increment = end - west
  if increment == 0.0 ||
    increment >= period ||
    (increment - width).abs() > 4.0 * 2.220446049250313e-16 * period {
    // Reduce in the signed frame. Rounding a negative start into [0,turn)
    // can move the end of a vanishing interval *behind* its start.
    let delta = if width > period / 2.0 { width - period } else { width }
    if period == 360.0 {
      // A binary remainder of a multi-turn decimal can be farther from
      // the normalized west than the entire width. Use the same phase
      // for both endpoints. Keep a recoverable width on that grid too.
      match (degree_units(west), degree_units(width)) {
        (Some(w), Some(d)) =>
          principal_phase((w + d) % 360000000000.0, 180000000000.0) / 1.0e9
        _ => box_degree_phase(west) + delta
      }
    } else {
      angle_remainder(box_phase(west, period) + delta, period)
    }
    // Keep the same input as the following box. A degree remainder can
    // otherwise lose the last decimal digit before box_degree_phase.
  } else if period == 360.0 {
    end
  } else {
    angle_remainder(end, period)
  }
}

///|
pub fn LonLatBox::new(
  west : Double,
  width : Double,
  south : Double,
  north : Double,
) -> LonLatBox raise HealpixError {
  if !finite(west) ||
    !finite(width) ||
    !finite(south) ||
    !finite(north) ||
    width < 0.0 ||
    width > 2.0 * @math.PI ||
    south < -@math.PI / 2.0 ||
    north > @math.PI / 2.0 ||
    south > north {
    raise InvalidAngle
  }
  let east = wrapped_east(west, width, 2.0 * @math.PI)
  {
    west: wrap_longitude(west),
    radian_bounds: (angle_remainder(west, 2.0 * @math.PI), east),
    width,
    south,
    north,
    latitude_bounds: None,
    longitude_bounds: None,
  }
}

///|
pub fn LonLatBox::degrees(
  west : Double,
  width : Double,
  south : Double,
  north : Double,
) -> LonLatBox raise HealpixError {
  if !finite(width) ||
    width < 0.0 ||
    width > 360.0 ||
    south < -90.0 ||
    north > 90.0 ||
    south > north {
    raise InvalidAngle
  }
  // Compute both endpoints in the input unit before conversion. Comparing
  // a rounded difference with a separately rounded width loses shared edges.
  let start = canonical_degrees(west)
  let box = LonLatBox::new(
    deg_to_rad(start),
    deg_to_rad(width),
    deg_to_rad(south),
    deg_to_rad(north),
  )
  let end = wrapped_east(west, width, 360.0)
  {
    ..box,
    longitude_bounds: Some((west, end, width)),
    latitude_bounds: Some((south, north)),
    width: if width > 0.0 && deg_to_rad(width) == 0.0 {
      1L.reinterpret_as_double()
    } else {
      box.width
    },
  }
}

///|
// Keep the whole-ring fast path and individual point checks identical.
fn LonLatBox::within_latitude(
  self : LonLatBox,
  lat : Double,
  degrees : Double,
) -> Bool {
  match self.latitude_bounds {
    Some((lo, hi)) => degrees >= lo && degrees <= hi
    None => lat >= self.south && lat <= self.north
  }
}

///|
// Normalize decimal aliases on their exact grid, before subtracting
// a full turn. Off-grid inputs retain the original binary remainder.
fn box_degree_phase(d : Double) -> Double {
  if degree_units(d) is Some(n) {
    box_phase(n, 360000000000.0) / 1.0e9
  } else {
    box_phase(d, 360.0)
  }
}

///|
pub fn LonLatBox::contains(self : LonLatBox, point : LonLat) -> Bool {
  if !self.within_latitude(point.lat, point.latitude_degrees()) {
    return false
  }
  let point = if self.longitude_bounds is Some(_) {
    let p = partition_meridian(point)
    // Two exact dyadic grid phases one reversible turn apart denote
    // the same knot. If the signed phase projects a decimal exactly,
    // prefer that shared key to an inexact positive degree projection.
    let signed = p.lon - 2.0 * @math.PI
    if point.lon_deg is None &&
      p.lon == grid_meridian(p.lon) &&
      signed + 2.0 * @math.PI == p.lon &&
      signed == grid_meridian(signed) &&
      (point.phase_lon == p.lon || point.phase_lon == signed) &&
      decimal_angle(signed, None) is Some(d) &&
      d / 90.0 * (@math.PI / 2.0) == signed {
      { ..p, lon_deg: Some(d), }
    } else {
      p
    }
  } else if point.ring_count == 0 &&
    point.lon_deg is Some(x) &&
    degree_units(x) is None {
    // Do not anchor a reversible degree inverse a second time on a
    // separately rounded western projection of the same endpoint.
    metric_point(point)
  } else {
    point
  }
  // Compare in the supplied unit. Adjacent degree values can project to
  // identical radians, including the end and start of adjacent partitions.
  let (at_west, at_east, west, east, width, turn) = match
    (self.longitude_bounds, point.lon_deg) {
    (Some((w, e, d)), Some(lon)) => {
      let x = box_degree_phase(lon)
      (x, x, box_degree_phase(w), box_degree_phase(e), d, 360.0)
    }
    (Some((w, e, _)), None) => {
      // Use one branch for both endpoints of every adjacent partition.
      let neg = point.phase_lon < 0.0
      let turn = 2.0 * @math.PI
      let x = box_phase(point.phase_lon, turn)
      (
        x,
        x,
        box_phase(deg_to_rad(degree_on_branch(w, neg)), turn),
        box_phase(deg_to_rad(degree_on_branch(e, neg)), turn),
        self.width,
        turn,
      )
    }
    (None, deg) => {
      let (w, e) = self.radian_bounds
      let turn = 2.0 * @math.PI
      // Compare each edge on its own branch. A signed western knot and
      // its positive projection may differ by several signed ulps after
      // wrapping. Never pick a point's phase based on the *opposite* edge:
      // the end of one box must compare just like the start of the next.
      fn at(bound : Double) -> Double {
        let phase = match deg {
          Some(d) => deg_to_rad(degree_on_branch(d, bound < 0.0))
          None => point.phase_lon
        }
        box_phase(phase, turn)
      }
      (at(w), at(e), box_phase(w, turn), box_phase(e, turn), self.width, turn)
    }
  }
  if width == 0.0 {
    false
  } else if width == turn {
    true
  } else if east == west ||
    ((if east > west { east - west } else { east - west + turn }) - width).abs() >
    turn / 2.0 {
    // When conversion or argument reduction rounds through the start,
    // the directed arc differs by a whole turn. Use the requested width
    // to distinguish a collapsed interval from its collapsed complement.
    width > turn / 2.0 || at_west == west
  } else if east > west {
    at_west >= west && at_east < east
  } else {
    at_west >= west || at_east < east
  }
}

///|
/// Pixel-center selection with the box's exact seam and endpoint semantics.
pub fn Grid::query_box(
  self : Grid,
  region : LonLatBox,
  max_pixels : Int32,
  max_work : Int32,
) -> PixelSet raise HealpixError {
  if max_pixels < 0 || max_work < 0 {
    raise ResourceLimit
  }
  let ranges : Array[PixelRange] = []
  let mut work = 0
  let mut selected = 0
  if region.width == 0.0 {
    return PixelSet::new(self, Ring, [])
  }
  // Scan the requested width, not a turn inferred from rounded endpoints.
  // The one-pixel padding below is larger than argument reduction errors
  // at every supported resolution. contains decides endpoint ownership.
  let east = region.west + region.width
  for number = 1; number <= self.ring_count(); number = number + 1 {
    if work >= max_work {
      raise ResourceLimit
    }
    work = work + 1
    let ring = self.ring_info(number)
    let knot = published_latitude(
      ring.latitude,
      self.exact_ring_degrees(number),
    )
    if !region.within_latitude(ring.latitude, knot) {
      continue
    }
    if region.width == 2.0 * @math.PI {
      if ring.count > max_pixels - selected {
        raise ResourceLimit
      }
      selected = selected + ring.count
      ranges.push({ start: ring.start, end: ring.start + ring.count, })
      continue
    }
    let step = ring.longitude_step()
    let mut low = @math.floor((region.west - ring.first_longitude) / step).to_int() -
      1
    let mut high = @math.ceil((east - ring.first_longitude) / step).to_int() + 1
    if high - low + 1 >= ring.count {
      low = 0
      high = ring.count - 1
    }
    for j = low; j <= high; j = j + 1 {
      if work >= max_work {
        raise ResourceLimit
      }
      work = work + 1
      let p = ring.start + modulo(j, ring.count)
      if region.contains(self.ring_center(p)) {
        if selected >= max_pixels {
          raise ResourceLimit
        }
        selected = selected + 1
        ranges.push({ start: p, end: p + 1, })
      }
    }
  }
  PixelSet::new(self, Ring, ranges)
}
