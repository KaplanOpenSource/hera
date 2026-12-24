// @vitest-environment node
import { describe, it, expect } from 'vitest';
import { BoxPlace } from '../src/elements/boxGrid/BoxPlace';
import { boxesOverlap, closeEmptyRows, dropBox, insertRows, openRows, resizeBox, shareWidths } from '../src/elements/boxGrid/boxGridPlaces';

const COLS = 12;

const box = (id: string, x: number, y: number, w: number, h = 1): BoxPlace => {
  return { id, x, y, w, h };
};

const byId = (places: BoxPlace[], id: string): BoxPlace => {
  const found = places.find((place) => {
    return place.id === id;
  });
  if (!found) {
    throw new Error(`no box ${id}`);
  }
  return found;
};

const expectNoOverlap = (places: BoxPlace[]) => {
  for (const a of places) {
    for (const b of places) {
      if (a.id !== b.id) {
        expect(boxesOverlap(a, b), `${a.id} overlaps ${b.id}`).toBe(false);
      }
    }
  }
};

describe('shareWidths', () => {
  it('gives the remainder to the last ones', () => {
    expect(shareWidths(3, 12)).toEqual([4, 4, 4]);
    expect(shareWidths(5, 12)).toEqual([2, 2, 2, 3, 3]);
    expect(shareWidths(2, 11)).toEqual([5, 6]);
  });
});

describe('dropBox: row sharing', () => {
  const twoHalves = [box('a', 0, 0, 6), box('b', 6, 0, 6), box('c', 0, 2, 12)];

  it('shares a full row of two among three', () => {
    const out = dropBox(twoHalves, 'c', 5, 0, COLS);
    expect(byId(out, 'a')).toEqual(box('a', 0, 0, 4));
    expect(byId(out, 'c')).toEqual(box('c', 4, 0, 4));
    expect(byId(out, 'b')).toEqual(box('b', 8, 0, 4));
    expectNoOverlap(out);
  });

  it('puts the dropped box where its centre lands', () => {
    const left = dropBox([box('a', 0, 0, 6), box('b', 6, 0, 6), box('c', 0, 2, 2)], 'c', 0, 0, COLS);
    expect(byId(left, 'c').x).toBe(0);
    expect(byId(left, 'a').x).toBe(4);
    expect(byId(left, 'b').x).toBe(8);
    const right = dropBox([box('a', 0, 0, 6), box('b', 6, 0, 6), box('c', 0, 2, 2)], 'c', 10, 0, COLS);
    expect(byId(right, 'a').x).toBe(0);
    expect(byId(right, 'b').x).toBe(4);
    expect(byId(right, 'c').x).toBe(8);
    expect(byId(right, 'c').w).toBe(4);
  });

  it('gives the dropped box the row line it lands on', () => {
    const before = [box('a', 0, 3, 6), box('b', 6, 3, 6), box('c', 0, 0, 12)];
    const out = dropBox(before, 'c', 0, 3, COLS);
    expect(byId(out, 'c').y).toBe(3);
    expectNoOverlap(out);
  });

  it('swaps two halves when one is dropped on the other', () => {
    const before = [box('a', 0, 0, 6), box('b', 6, 0, 6)];
    const out = dropBox(before, 'a', 6, 0, COLS);
    expect(byId(out, 'b')).toEqual(box('b', 0, 0, 6));
    expect(byId(out, 'a')).toEqual(box('a', 6, 0, 6));
  });

  it('keeps the list order of the input', () => {
    const out = dropBox(twoHalves, 'c', 5, 0, COLS);
    expect(out.map((place) => {
      return place.id;
    })).toEqual(['a', 'b', 'c']);
  });
});

describe('dropBox: free space', () => {
  it('lands in free space and changes nothing else', () => {
    const before = [box('a', 0, 0, 6), box('b', 0, 2, 6), box('c', 6, 4, 3, 2)];
    const out = dropBox(before, 'b', 6, 0, COLS);
    expect(byId(out, 'a')).toEqual(before[0]);
    expect(byId(out, 'c')).toEqual(before[2]);
    expect(byId(out, 'b')).toEqual(box('b', 6, 0, 6));
  });

  it('keeps empty rows above a dropped box', () => {
    const out = dropBox([box('a', 0, 0, 6)], 'a', 0, 5, COLS);
    expect(byId(out, 'a').y).toBe(5);
  });
});

describe('dropBox: minimum width', () => {
  it('goes to the first free row below when sharing is too narrow', () => {
    const row: BoxPlace[] = [];
    for (let index = 0; index < 6; index++) {
      row.push(box(`r${index}`, index * 2, 0, 2));
    }
    const before = [...row, box('d', 0, 1, 2), box('n', 0, 3, 4)];
    const out = dropBox(before, 'n', 4, 0, COLS);
    for (const place of row) {
      expect(byId(out, place.id)).toEqual(place);
    }
    expect(byId(out, 'n')).toEqual(box('n', 4, 1, 4));
    expectNoOverlap(out);
  });

  it('skips taken rows below', () => {
    const row: BoxPlace[] = [];
    for (let index = 0; index < 6; index++) {
      row.push(box(`r${index}`, index * 2, 0, 2));
    }
    const before = [...row, box('d', 0, 1, 12), box('n', 0, 4, 4)];
    const out = dropBox(before, 'n', 0, 0, COLS);
    expect(byId(out, 'n').y).toBe(2);
    expectNoOverlap(out);
  });
});

describe('dropBox: tall boxes', () => {
  it('moves boxes below a tall dropped box down', () => {
    const before = [box('a', 0, 0, 6), box('b', 6, 0, 6), box('c', 0, 1, 12), box('t', 0, 5, 6, 3)];
    const out = dropBox(before, 't', 6, 0, COLS);
    expect(byId(out, 't')).toEqual(box('t', 8, 0, 4, 3));
    expect(byId(out, 'c').y).toBe(3);
    expectNoOverlap(out);
  });

  it('counts a tall box that covers the row line as part of the row', () => {
    const before = [box('t', 6, 0, 6, 3), box('a', 0, 1, 6), box('n', 0, 5, 12)];
    const out = dropBox(before, 'n', 0, 1, COLS);
    expect(byId(out, 'a')).toEqual(box('a', 0, 1, 4));
    expect(byId(out, 'n')).toEqual(box('n', 4, 1, 4));
    expect(byId(out, 't')).toEqual(box('t', 8, 0, 4, 3));
    expectNoOverlap(out);
  });

  it('moves a tall box down when the shared row now covers it', () => {
    const before = [box('a', 0, 0, 2, 3), box('b', 2, 0, 10), box('t', 2, 1, 2, 2), box('n', 0, 6, 12)];
    const out = dropBox(before, 'n', 0, 0, COLS);
    expect(byId(out, 'a')).toEqual(box('a', 0, 0, 4, 3));
    expect(byId(out, 'n')).toEqual(box('n', 4, 0, 4));
    expect(byId(out, 'b')).toEqual(box('b', 8, 0, 4));
    expect(byId(out, 't')).toEqual(box('t', 2, 3, 2, 2));
    expectNoOverlap(out);
  });
});

describe('dropBox: the row a box left', () => {
  it('keeps the widths of the boxes left behind', () => {
    const before = [box('a', 0, 0, 4), box('b', 4, 0, 4), box('c', 8, 0, 4), box('d', 0, 1, 6), box('e', 6, 1, 6)];
    const out = dropBox(before, 'b', 0, 1, COLS);
    expect(byId(out, 'a')).toEqual(box('a', 0, 0, 4));
    expect(byId(out, 'c')).toEqual(box('c', 8, 0, 4));
    expect(byId(out, 'b')).toEqual(box('b', 0, 1, 4));
    expect(byId(out, 'd')).toEqual(box('d', 4, 1, 4));
    expect(byId(out, 'e')).toEqual(box('e', 8, 1, 4));
    expectNoOverlap(out);
  });
});

describe('resizeBox', () => {
  it('moves covered boxes down, and what they then cover', () => {
    const before = [box('a', 0, 0, 6), box('b', 6, 0, 6), box('c', 6, 1, 6), box('d', 0, 2, 12)];
    const out = resizeBox(before, 'a', box('a', 0, 0, 8, 2), COLS);
    expect(byId(out, 'a')).toEqual(box('a', 0, 0, 8, 2));
    expect(byId(out, 'b')).toEqual(box('b', 6, 2, 6));
    expect(byId(out, 'c')).toEqual(box('c', 6, 3, 6));
    expect(byId(out, 'd')).toEqual(box('d', 0, 4, 12));
    expectNoOverlap(out);
  });

  it('never shrinks other boxes', () => {
    const before = [box('a', 0, 0, 6), box('b', 6, 0, 6)];
    const out = resizeBox(before, 'a', box('a', 0, 0, 9), COLS);
    expect(byId(out, 'b').w).toBe(6);
    expect(byId(out, 'b').y).toBe(1);
  });

  it('changes nothing else when there is room', () => {
    const before = [box('a', 0, 0, 4), box('b', 8, 0, 4)];
    const out = resizeBox(before, 'a', box('a', 0, 0, 8), COLS);
    expect(byId(out, 'b')).toEqual(before[1]);
  });

  it('keeps the box inside the grid', () => {
    const out = resizeBox([box('a', 6, 0, 6)], 'a', box('a', 6, 0, 9), COLS);
    expect(byId(out, 'a').w).toBe(6);
  });
});

describe('closeEmptyRows', () => {
  it('moves the boxes below a fully empty row up', () => {
    const out = closeEmptyRows([box('a', 0, 0, 6), box('b', 0, 2, 12), box('c', 0, 5, 4, 2)]);
    expect(out).toEqual([box('a', 0, 0, 6), box('b', 0, 1, 12), box('c', 0, 2, 4, 2)]);
  });

  it('closes empty rows at the top', () => {
    expect(closeEmptyRows([box('a', 3, 4, 6)])).toEqual([box('a', 3, 0, 6)]);
  });

  it('never moves a box up next to others when no row is fully empty', () => {
    const before = [box('a', 0, 0, 6), box('t', 6, 0, 6, 3), box('b', 0, 2, 6)];
    expect(closeEmptyRows(before)).toEqual(before);
  });

  it('keeps the list order and the same objects for boxes that do not move', () => {
    const before = [box('b', 0, 3, 12), box('a', 0, 0, 12)];
    const out = closeEmptyRows(before);
    expect(out.map((place) => {
      return place.id;
    })).toEqual(['b', 'a']);
    expect(out[1]).toBe(before[1]);
  });
});

describe('openRows', () => {
  it('moves every box at the row or below down by the count', () => {
    const before = [box('a', 0, 0, 12), box('b', 0, 1, 6), box('c', 6, 1, 6, 2), box('d', 0, 3, 12)];
    expect(openRows(before, 1, 2)).toEqual([box('a', 0, 0, 12), box('b', 0, 3, 6), box('c', 6, 3, 6, 2), box('d', 0, 5, 12)]);
  });

  it('moves nothing when the row is below every box, and keeps the same objects', () => {
    const before = [box('a', 0, 0, 12), box('b', 0, 1, 12)];
    const out = openRows(before, 2, 1);
    expect(out).toEqual(before);
    expect(out[0]).toBe(before[0]);
  });

  it('moves every box when opening at the top', () => {
    expect(openRows([box('a', 0, 0, 12), box('b', 0, 2, 12)], 0, 1)).toEqual([box('a', 0, 1, 12), box('b', 0, 3, 12)]);
  });
});

describe('insertRows', () => {
  it('has a line above, between and below the rows, but none inside a tall box', () => {
    expect(insertRows([box('a', 0, 0, 6), box('t', 6, 0, 6, 3), box('b', 0, 3, 12)])).toEqual([0, 3, 4]);
  });

  it('has one line at the top when there are no boxes', () => {
    expect(insertRows([])).toEqual([0]);
  });
});
