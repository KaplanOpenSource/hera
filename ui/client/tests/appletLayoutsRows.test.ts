// @vitest-environment node
import { describe, it, expect } from 'vitest';
import { AppletItemKind, AppletLayout, AppletLayoutItem } from '../src/components/applet/layout/AppletLayout';
import { layoutForWorkflow, withItemRemoved } from '../src/components/applet/layout/appletLayouts';
import { WorkflowBlock } from '../src/shared/types';

const block = (params: { [key: string]: any }): WorkflowBlock => {
  return { nodeList: ['P'], nodes: { P: { type: 'general.Parameters', Execution: { input_parameters: params } } } };
};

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

describe('withItemRemoved closes empty rows', () => {
  it('moves the boxes below up when a hidden box leaves its row empty', () => {
    const layout: AppletLayout = { items: [param('a', 0, 0, 12), param('b', 0, 1, 12), param('c', 0, 2, 12)] };

    expect(rowsOf(withItemRemoved(layout, 'param:P:b'))).toEqual([['param:P:a', 0], ['param:P:b', 1], ['param:P:c', 1]]);
  });

  it('keeps the rows when the removed box shared its row', () => {
    const layout: AppletLayout = { items: [param('a', 0, 0, 6), param('b', 6, 0, 6), param('c', 0, 1, 12)] };

    expect(rowsOf(withItemRemoved(layout, 'param:P:b'))).toEqual([['param:P:a', 0], ['param:P:b', 0], ['param:P:c', 1]]);
  });

  it('closes the row of a deleted text', () => {
    const layout: AppletLayout = {
      items: [{ id: 't', kind: AppletItemKind.Text, text: 'x', x: 0, y: 0, w: 12, h: 2 }, param('a', 0, 2, 12)],
    };

    expect(rowsOf(withItemRemoved(layout, 't'))).toEqual([['param:P:a', 0]]);
  });

  it('counts only shown boxes and leaves hidden ones in their saved place', () => {
    const layout: AppletLayout = { items: [param('a', 0, 0, 12), param('h', 0, 1, 12, true), param('b', 0, 2, 12), param('c', 0, 3, 12)] };

    const removed = withItemRemoved(layout, 'param:P:b');

    expect(rowsOf(removed)).toEqual([['param:P:a', 0], ['param:P:h', 1], ['param:P:b', 2], ['param:P:c', 1]]);
  });
});

describe('layoutForWorkflow closes empty rows', () => {
  it('closes the row of a shown parameter the workflow no longer has', () => {
    const layout: AppletLayout = { items: [param('a', 0, 0, 12), param('gone', 0, 1, 12), param('c', 0, 2, 12)] };

    expect(rowsOf(layoutForWorkflow(layout, block({ a: 1, c: 3 })))).toEqual([['param:P:a', 0], ['param:P:c', 1]]);
  });

  it('closes rows before it adds a new parameter at the bottom', () => {
    const layout: AppletLayout = { items: [param('gone', 0, 0, 12), param('a', 0, 1, 12)] };

    expect(rowsOf(layoutForWorkflow(layout, block({ a: 1, extra: 2 })))).toEqual([['param:P:a', 0], ['param:P:extra', 1]]);
  });

  it('changes no row when nothing shown was dropped', () => {
    const layout: AppletLayout = { items: [param('a', 0, 3, 12), param('gone', 0, 0, 12, true)] };

    expect(rowsOf(layoutForWorkflow(layout, block({ a: 1 })))).toEqual([['param:P:a', 3]]);
  });
});
