import { BoxPlace } from './BoxPlace';

// The narrowest a box may become when a row is shared.
export const MIN_BOX_WIDTH = 2;

export const boxesOverlap = (a: BoxPlace, b: BoxPlace): boolean => {
  return a.x < b.x + b.w && b.x < a.x + a.w && a.y < b.y + b.h && b.y < a.y + a.h;
};

export const overlapsAny = (place: BoxPlace, others: BoxPlace[]): boolean => {
  for (const other of others) {
    if (other.id !== place.id && boxesOverlap(place, other)) {
      return true;
    }
  }
  return false;
};

// Moves the box down until it overlaps none of the others.
export const firstFreeY = (place: BoxPlace, others: BoxPlace[], fromY: number): number => {
  let y = fromY;
  while (overlapsAny({ ...place, y }, others)) {
    y += 1;
  }
  return y;
};

// Keeps the fixed boxes, then moves each other box down past anything it overlaps.
export const settleDown = (fixed: BoxPlace[], rest: BoxPlace[]): BoxPlace[] => {
  const placed = [...fixed];
  const sorted = [...rest].sort((a, b) => {
    if (a.y !== b.y) {
      return a.y - b.y;
    }
    return a.x - b.x;
  });
  for (const place of sorted) {
    placed.push({ ...place, y: firstFreeY(place, placed, place.y) });
  }
  return placed;
};

// Returns the new places in the same order as the old list.
export const inOrderOf = (before: BoxPlace[], after: BoxPlace[]): BoxPlace[] => {
  const byId: { [key: string]: BoxPlace } = {};
  for (const place of after) {
    byId[place.id] = place;
  }
  const out: BoxPlace[] = [];
  for (const place of before) {
    if (byId[place.id]) {
      out.push(byId[place.id]);
    }
  }
  return out;
};

// The boxes that cover the given row line.
export const boxesOnRow = (places: BoxPlace[], y: number): BoxPlace[] => {
  const row: BoxPlace[] = [];
  for (const place of places) {
    if (place.y <= y && y < place.y + place.h) {
      row.push(place);
    }
  }
  return row;
};

// Closes every row that no box covers: the boxes below move up one row per closed row.
export const closeEmptyRows = (places: BoxPlace[]): BoxPlace[] => {
  let bottom = 0;
  for (const place of places) {
    bottom = Math.max(bottom, place.y + place.h);
  }
  const emptyRows: number[] = [];
  for (let y = 0; y < bottom; y++) {
    if (boxesOnRow(places, y).length === 0) {
      emptyRows.push(y);
    }
  }
  return places.map((place) => {
    let shift = 0;
    for (const row of emptyRows) {
      if (row < place.y) {
        shift += 1;
      }
    }
    if (shift === 0) {
      return place;
    }
    return { ...place, y: place.y - shift };
  });
};

// Splits the row width: each gets floor(cols / n), the last ones get the remainder.
export const shareWidths = (count: number, cols: number): number[] => {
  const base = Math.floor(cols / count);
  const extra = cols - base * count;
  const widths: number[] = [];
  for (let index = 0; index < count; index++) {
    let width = base;
    if (index >= count - extra) {
      width += 1;
    }
    widths.push(width);
  }
  return widths;
};

const centreOf = (place: BoxPlace): number => {
  return place.x + place.w / 2;
};

// Row boxes left to right, with the dropped box put in by its centre.
export const rowOrder = (row: BoxPlace[], dropped: BoxPlace): BoxPlace[] => {
  const sorted = [...row].sort((a, b) => {
    return a.x - b.x;
  });
  let index = 0;
  while (index < sorted.length && centreOf(sorted[index]) <= centreOf(dropped)) {
    index += 1;
  }
  sorted.splice(index, 0, dropped);
  return sorted;
};

// Gives the row boxes equal widths, side by side.
export const shareRow = (ordered: BoxPlace[], cols: number): BoxPlace[] => {
  const widths = shareWidths(ordered.length, cols);
  const out: BoxPlace[] = [];
  let x = 0;
  for (const [index, place] of ordered.entries()) {
    out.push({ ...place, x, w: widths[index] });
    x += widths[index];
  }
  return out;
};

const clampX = (x: number, w: number, cols: number): number => {
  return Math.max(0, Math.min(x, cols - w));
};

// The places after the box with this id is dropped with its top left at x, y.
export const dropBox = (before: BoxPlace[], id: string, x: number, y: number, cols: number): BoxPlace[] => {
  const moving = before.find((place) => {
    return place.id === id;
  });
  if (!moving) {
    return before;
  }
  const others = before.filter((place) => {
    return place.id !== id;
  });
  const dropY = Math.max(0, y);
  const dropped = { ...moving, x: clampX(x, moving.w, cols), y: dropY };
  if (!overlapsAny(dropped, others)) {
    return inOrderOf(before, [...others, dropped]);
  }
  const row = boxesOnRow(others, dropY);
  if (row.length === 0) {
    return inOrderOf(before, settleDown([dropped], others));
  }
  if (Math.floor(cols / (row.length + 1)) < MIN_BOX_WIDTH) {
    const below = { ...dropped, y: firstFreeY(dropped, others, dropY + 1) };
    return inOrderOf(before, [...others, below]);
  }
  const shared = shareRow(rowOrder(row, dropped), cols);
  const rest = others.filter((place) => {
    return !row.includes(place);
  });
  return inOrderOf(before, settleDown(shared, rest));
};

// The places after the box with this id is resized to the given place.
export const resizeBox = (before: BoxPlace[], id: string, place: BoxPlace, cols: number): BoxPlace[] => {
  const w = Math.max(1, Math.min(place.w, cols - place.x));
  const resized = { ...place, id, w, h: Math.max(1, place.h) };
  const others = before.filter((other) => {
    return other.id !== id;
  });
  return inOrderOf(before, settleDown([resized], others));
};

// Every box at row y or below moves down by count rows.
export const openRows = (places: BoxPlace[], y: number, count: number): BoxPlace[] => {
  return places.map((place) => {
    if (place.y < y) {
      return place;
    }
    return { ...place, y: place.y + count };
  });
};

// The row lines where a new box can go: from the top to the bottom, but none inside a box.
export const insertRows = (places: BoxPlace[]): number[] => {
  let bottom = 0;
  for (const place of places) {
    bottom = Math.max(bottom, place.y + place.h);
  }
  const rows: number[] = [];
  for (let y = 0; y <= bottom; y++) {
    const spanned = places.some((place) => {
      return place.y < y && y < place.y + place.h;
    });
    if (!spanned) {
      rows.push(y);
    }
  }
  return rows;
};
