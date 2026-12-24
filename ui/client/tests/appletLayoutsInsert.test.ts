// @vitest-environment node
import { describe, it, expect } from 'vitest';
import { AppletItemKind, AppletLayout, AppletLayoutItem, AppletTextSize } from '../src/components/applet/layout/AppletLayout';
import { withItemRestored, withNewText } from '../src/components/applet/layout/appletLayouts';

const param = (path: string, x: number, y: number, w: number, hidden?: boolean): AppletLayoutItem => {
  const item: AppletLayoutItem = { id: `param:P:${path}`, kind: AppletItemKind.Param, nodeName: 'P', path, x, y, w, h: 1 };
  if (hidden) {
    item.hidden = true;
  }
  return item;
};

const rowsOf = (layout: AppletLayout) => {
  return layout.items.map(item => [item.id, item.y]);
};

describe('withNewText at a row', () => {
  it('opens rows for the text and moves the boxes from that row down', () => {
    const layout: AppletLayout = { items: [param('a', 0, 0, 12), param('b', 0, 1, 6), param('c', 6, 1, 6)] };

    const added = withNewText(layout, 1);

    expect(rowsOf(added)).toEqual([['param:P:a', 0], ['param:P:b', 3], ['param:P:c', 3], ['text-1', 1]]);
    expect(added.items[3]).toEqual({ id: 'text-1', kind: AppletItemKind.Text, text: '', size: AppletTextSize.Normal, x: 0, y: 1, w: 12, h: 2 });
  });

  it('adds at the top and at the bottom', () => {
    const layout: AppletLayout = { items: [param('a', 0, 0, 12)] };

    expect(rowsOf(withNewText(layout, 0))).toEqual([['param:P:a', 2], ['text-1', 0]]);
    expect(rowsOf(withNewText(layout, 1))).toEqual([['param:P:a', 0], ['text-1', 1]]);
  });

  it('adds the first text to an empty layout at row 0', () => {
    expect(rowsOf(withNewText({ items: [] }, 0))).toEqual([['text-1', 0]]);
  });

  it('does not move hidden boxes', () => {
    const layout: AppletLayout = { items: [param('a', 0, 0, 12), param('h', 3, 1, 4, true), param('b', 0, 1, 12)] };

    const added = withNewText(layout, 1);

    expect(added.items[1]).toEqual(param('h', 3, 1, 4, true));
    expect(rowsOf(added)).toEqual([['param:P:a', 0], ['param:P:h', 1], ['param:P:b', 3], ['text-1', 1]]);
  });

  it('closes empty rows afterwards', () => {
    const layout: AppletLayout = { items: [param('a', 0, 0, 12), param('b', 0, 4, 12)] };

    expect(rowsOf(withNewText(layout, 1))).toEqual([['param:P:a', 0], ['param:P:b', 3], ['text-1', 1]]);
  });
});

describe('withItemRestored at a row', () => {
  it('shows the box full width at that row and moves the boxes from that row down', () => {
    const layout: AppletLayout = { items: [param('a', 0, 0, 12), param('h', 3, 5, 4, true), param('b', 0, 1, 12)] };

    const restored = withItemRestored(layout, 'param:P:h', 1);

    expect(restored.items[1]).toEqual(param('h', 0, 1, 12));
    expect(rowsOf(restored)).toEqual([['param:P:a', 0], ['param:P:h', 1], ['param:P:b', 2]]);
  });

  it('opens as many rows as the box is tall', () => {
    const tall: AppletLayoutItem = { ...param('h', 0, 0, 12, true), h: 2 };
    const layout: AppletLayout = { items: [param('a', 0, 0, 12), tall] };

    expect(rowsOf(withItemRestored(layout, 'param:P:h', 0))).toEqual([['param:P:a', 2], ['param:P:h', 0]]);
  });

  it('does not move the other hidden boxes', () => {
    const layout: AppletLayout = { items: [param('h', 0, 2, 12, true), param('g', 0, 0, 6, true), param('a', 0, 0, 12)] };

    const restored = withItemRestored(layout, 'param:P:h', 0);

    expect(restored.items[1]).toEqual(param('g', 0, 0, 6, true));
    expect(rowsOf(restored)).toEqual([['param:P:h', 0], ['param:P:g', 0], ['param:P:a', 1]]);
  });

  it('closes empty rows afterwards', () => {
    const layout: AppletLayout = { items: [param('a', 0, 2, 12), param('h', 0, 0, 12, true)] };

    expect(rowsOf(withItemRestored(layout, 'param:P:h', 3))).toEqual([['param:P:a', 0], ['param:P:h', 1]]);
  });
});
