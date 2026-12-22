// @vitest-environment node
import { describe, it, expect } from 'vitest';
import { AppletItemKind, AppletLayout, AppletTextSize } from '../src/components/applet/layout/AppletLayout';
import {
  defaultLayout,
  hiddenItems,
  itemLabel,
  layoutForWorkflow,
  paramLeafOf,
  shownParamLabel,
  shownPlaces,
  withItemRemoved,
  withItemRestored,
  withLabel,
  withNewText,
  withPlaces,
  withText,
} from '../src/components/applet/layout/appletLayouts';
import { WorkflowBlock } from '../src/shared/types';

const paramsNode = (params: { [key: string]: any }) => {
  return { type: 'general.Parameters', Execution: { input_parameters: params } };
};

const twoNodes = (): WorkflowBlock => {
  return {
    nodeList: ['First', 'run', 'Second'],
    nodes: {
      First: paramsNode({ name: 'a' }),
      run: { type: 'general.RunOsCommand', Execution: { input_parameters: { Command: 'ls' } } },
      Second: paramsNode({ count: 3, mesh: { fine: true } }),
    },
  };
};

const idsOf = (layout: AppletLayout) => {
  return layout.items.map(item => item.id);
};

describe('defaultLayout', () => {
  it('is only the title when there is no Parameters node', () => {
    const block: WorkflowBlock = { nodeList: ['run'], nodes: { run: { type: 'general.RunOsCommand' } } };

    expect(defaultLayout(block)).toEqual({
      items: [{ id: 'title', kind: AppletItemKind.Title, x: 0, y: 0, w: 12, h: 1 }],
    });
  });

  it('is the title, then a heading and one row per value for each node', () => {
    const layout = defaultLayout(twoNodes());

    expect(idsOf(layout)).toEqual([
      'title',
      'heading:First',
      'param:First:name',
      'heading:Second',
      'param:Second:count',
      'param:Second:mesh.fine',
    ]);
    expect(layout.items.map(item => item.y)).toEqual([0, 1, 2, 3, 4, 5]);
    expect(layout.items[1]).toMatchObject({ kind: AppletItemKind.Text, text: 'First', size: AppletTextSize.Heading, w: 12 });
    expect(layout.items[5]).toMatchObject({ kind: AppletItemKind.Param, nodeName: 'Second', path: 'mesh.fine', x: 0, w: 12, h: 1 });
  });
});

describe('layoutForWorkflow', () => {
  it('is the default layout when there is no layout', () => {
    expect(layoutForWorkflow(undefined, twoNodes())).toEqual(defaultLayout(twoNodes()));
  });

  it('drops a value the workflow no longer has', () => {
    const layout = defaultLayout(twoNodes());
    const block = twoNodes();
    block.nodes!.Second = paramsNode({ count: 3 });

    expect(idsOf(layoutForWorkflow(layout, block))).not.toContain('param:Second:mesh.fine');
    expect(idsOf(layoutForWorkflow(layout, block))).toContain('param:Second:count');
  });

  it('drops a hidden value the workflow no longer has', () => {
    const layout = withItemRemoved(defaultLayout(twoNodes()), 'param:First:name');
    const block = twoNodes();
    block.nodes!.First = paramsNode({});

    expect(idsOf(layoutForWorkflow(layout, block))).not.toContain('param:First:name');
  });

  it('adds a new value at the bottom', () => {
    const layout = defaultLayout(twoNodes());
    const block = twoNodes();
    block.nodes!.First = paramsNode({ name: 'a', extra: 'b' });

    const fitted = layoutForWorkflow(layout, block);

    expect(fitted.items.slice(0, 6)).toEqual(layout.items);
    expect(fitted.items[6]).toMatchObject({ id: 'param:First:extra', kind: AppletItemKind.Param, nodeName: 'First', path: 'extra', x: 0, y: 6, w: 12, h: 1 });
  });

  it('finds a value by its node and path, not by the box id', () => {
    const layout: AppletLayout = { items: [{ id: 'mine', kind: AppletItemKind.Param, nodeName: 'First', path: 'name', x: 0, y: 0, w: 6, h: 1 }] };
    const block: WorkflowBlock = { nodeList: ['First'], nodes: { First: paramsNode({ name: 'a' }) } };

    expect(layoutForWorkflow(layout, block)).toEqual(layout);
  });

  it('keeps a hidden value hidden', () => {
    const layout = withItemRemoved(defaultLayout(twoNodes()), 'param:First:name');

    expect(layoutForWorkflow(layout, twoNodes())).toEqual(layout);
  });
});

describe('withPlaces', () => {
  it('sets the places the grid gives and keeps the others', () => {
    const layout = defaultLayout(twoNodes());

    const placed = withPlaces(layout, [{ id: 'title', x: 2, y: 3, w: 4, h: 2 }]);

    expect(placed.items[0]).toMatchObject({ id: 'title', x: 2, y: 3, w: 4, h: 2 });
    expect(placed.items.slice(1)).toEqual(layout.items.slice(1));
  });
});

describe('shownPlaces', () => {
  it('gives the places of the shown boxes only', () => {
    const hidden = withItemRemoved(defaultLayout(twoNodes()), 'param:First:name');

    const places = shownPlaces(hidden);

    expect(places.map(place => place.id)).not.toContain('param:First:name');
    expect(places[0]).toEqual({ id: 'title', x: 0, y: 0, w: 12, h: 1 });
    expect(places.length).toBe(hidden.items.length - 1);
  });
});

describe('withItemRemoved and withItemRestored', () => {
  it('hides a parameter and brings it back full width at the bottom', () => {
    const layout = withPlaces(defaultLayout(twoNodes()), [{ id: 'param:First:name', x: 0, y: 2, w: 4, h: 1 }]);

    const hidden = withItemRemoved(layout, 'param:First:name');
    expect(hidden.items[2].hidden).toBe(true);
    expect(hiddenItems(hidden).map(item => item.id)).toEqual(['param:First:name']);

    const restored = withItemRestored(hidden, 'param:First:name', 5);
    expect(restored.items[2].hidden).toBeUndefined();
    expect(restored.items[2]).toMatchObject({ x: 0, y: 5, w: 12, h: 1 });
    expect(hiddenItems(restored)).toEqual([]);
  });

  it('hides the title', () => {
    const hidden = withItemRemoved(defaultLayout(twoNodes()), 'title');

    expect(hiddenItems(hidden).map(item => item.id)).toEqual(['title']);
  });

  it('deletes a text', () => {
    const removed = withItemRemoved(defaultLayout(twoNodes()), 'heading:First');

    expect(idsOf(removed)).not.toContain('heading:First');
    expect(hiddenItems(removed)).toEqual([]);
  });
});

describe('withNewText and withText', () => {
  it('adds an empty normal text at the bottom with a free id', () => {
    const layout = withNewText(withNewText(defaultLayout(twoNodes()), 6), 8);

    expect(layout.items[6]).toEqual({ id: 'text-1', kind: AppletItemKind.Text, text: '', size: AppletTextSize.Normal, x: 0, y: 6, w: 12, h: 2 });
    expect(layout.items[7]).toMatchObject({ id: 'text-2', y: 8 });
  });

  it('sets the text and size of one text', () => {
    const layout = withText(withNewText(defaultLayout(undefined), 1), 'text-1', 'Hello\nworld', AppletTextSize.Small);

    expect(layout.items[1]).toMatchObject({ id: 'text-1', text: 'Hello\nworld', size: AppletTextSize.Small });
    expect(layout.items[0]).toEqual(defaultLayout(undefined).items[0]);
  });
});

describe('paramLeafOf and itemLabel', () => {
  it('finds the value of a parameter box', () => {
    expect(paramLeafOf(twoNodes(), 'Second', 'count')?.value).toBe(3);
    expect(paramLeafOf(twoNodes(), 'Second', 'gone')).toBeUndefined();
  });

  it('names each kind of box', () => {
    const layout = defaultLayout(twoNodes());

    expect(itemLabel(layout.items[0], twoNodes())).toBe('Title');
    expect(itemLabel(layout.items[2], twoNodes())).toBe('First / Name');
    expect(itemLabel(layout.items[1], twoNodes())).toBe('First');
  });
});

describe('withLabel and shownParamLabel', () => {
  it('sets a label and shows it instead of the own name', () => {
    const layout = withLabel(defaultLayout(twoNodes()), 'param:First:name', 'Case name');

    expect(layout.items[2]).toMatchObject({ id: 'param:First:name', label: 'Case name' });
    expect(shownParamLabel(layout.items[2], 'Name')).toBe('Case name');
    expect(layout.items[0]).toEqual(defaultLayout(twoNodes()).items[0]);
  });

  it('removes the label when it is cleared, so the own name shows again', () => {
    const labelled = withLabel(defaultLayout(twoNodes()), 'param:First:name', 'Case name');

    const cleared = withLabel(labelled, 'param:First:name', '');

    expect('label' in cleared.items[2]).toBe(false);
    expect(cleared).toEqual(defaultLayout(twoNodes()));
    expect(shownParamLabel(cleared.items[2], 'Name')).toBe('Name');
  });
});
