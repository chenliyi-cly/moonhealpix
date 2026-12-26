///|
/// Longitude interval is [west, west + width), wrapping at 2*pi.
/// Latitude interval is closed. width=0 is empty, width=2*pi is full longitude.
pub struct LonLatBox {
  west : Double
  priv east : Double
  priv latitude_bounds : (Double, Double)?
  width : Double
  south : Double
  north : Double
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
    wrap_angle(wrap_angle(west, period) + width, period)
  } else {
    wrap_angle(end, period)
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
    east,
    width,
    south,
    north,
    latitude_bounds: None,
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
  let start = wrap_angle(west, 360.0)
  let box = LonLatBox::new(
    deg_to_rad(start),
    deg_to_rad(width),
    deg_to_rad(south),
    deg_to_rad(north),
  )
  {
    ..box,
    latitude_bounds: Some((south, north)),
    east: deg_to_rad(wrapped_east(west, width, 360.0)),
  }
}

///|
// Keep the whole-ring fast path and individual point checks identical.
fn LonLatBox::within_latitude(
  self : LonLatBox,
  lat : Double,
  degrees : Double?,
) -> Bool {
  match (self.latitude_bounds, degrees) {
    (Some((lo, hi)), Some(x)) => x >= lo && x <= hi
    _ => lat >= self.south && lat <= self.north
  }
}

///|
pub fn LonLatBox::contains(self : LonLatBox, point : LonLat) -> Bool {
  if !self.within_latitude(point.lat, point.lat_deg) || self.width == 0.0 {
    return false
  }
  if self.width == 2.0 * @math.PI {
    return true
  }
  if self.east > self.west {
    point.lon >= self.west && point.lon < self.east
  } else if self.east < self.west {
    point.lon >= self.west || point.lon < self.east
  } else {
    // Rounding can collapse a very narrow interval or its complement.
    self.width > @math.PI || point.lon == self.west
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
  // Derive candidate spans from the same endpoints used by contains,
  // including a collapsed narrow interval or near-full turn.
  let east = if region.east < region.west ||
    (region.east == region.west && region.width > @math.PI) {
    region.east + 2.0 * @math.PI
  } else {
    region.east
  }
  for number = 1; number <= self.ring_count(); number = number + 1 {
    if work >= max_work {
      raise ResourceLimit
    }
    work = work + 1
    let ring = self.ring_info(number)
    if !region.within_latitude(ring.latitude, self.exact_ring_degrees(number)) {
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
