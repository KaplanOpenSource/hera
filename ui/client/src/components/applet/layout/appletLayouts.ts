import { BoxPlace } from '../../../elements/boxGrid/BoxPlace';
import { closeEmptyRows, openRows } from '../../../elements/boxGrid/boxGridPlaces';
import { WorkflowBlock } from '../../../shared/types';
import { AppletParamLeaf, paramLeavesOf, parametersNodeNames } from '../appletParams';
import {
  APPLET_GRID_COLS,
  AppletItemKind,
  AppletLayout,
  AppletLayoutItem,
  AppletTextSize,
} from './AppletLayout';

const TITLE_ID = 'title';
const NEW_TEXT_HEIGHT = 2;

// The id of the box of one parameter value.
const paramItemId = (nodeName: string, path: string) => {
  return `param:${nodeName}:${path}`;
};

// The values of one general.Parameters node.
const leavesOfNode = (block: WorkflowBlock | undefined, nodeName: string): AppletParamLeaf[] => {
  return paramLeavesOf(block?.nodes?.[nodeName]?.Execution?.input_parameters ?? {});
};

// The value a parameter box shows, or undefined when the workflow no longer has it.
export const paramLeafOf = (block: WorkflowBlock | undefined, nodeName: string, path: string) => {
  return leavesOfNode(block, nodeName).find(leaf => leaf.path === path);
};

// The first free row below the boxes that are shown.
const bottomOf = (items: AppletLayoutItem[]) => {
  let bottom = 0;
  for (const item of items) {
    if (!item.hidden && item.y + item.h > bottom) {
      bottom = item.y + item.h;
    }
  }
  return bottom;
};

// A full-width box of one parameter value.
const paramItem = (nodeName: string, path: string, y: number): AppletLayoutItem => {
  return { id: paramItemId(nodeName, path), kind: AppletItemKind.Param, nodeName, path, x: 0, y, w: APPLET_GRID_COLS, h: 1 };
};

// Today's look: the title, then per Parameters node a heading and one row per value.
export const defaultLayout = (block: WorkflowBlock | undefined): AppletLayout => {
  const items: AppletLayoutItem[] = [{ id: TITLE_ID, kind: AppletItemKind.Title, x: 0, y: 0, w: APPLET_GRID_COLS, h: 1 }];
  let y = 1;
  for (const nodeName of parametersNodeNames(block)) {
    items.push({
      id: `heading:${nodeName}`,
      kind: AppletItemKind.Text,
      text: nodeName,
      size: AppletTextSize.Heading,
      x: 0,
      y,
      w: APPLET_GRID_COLS,
      h: 1,
    });
    y += 1;
    for (const leaf of leavesOfNode(block, nodeName)) {
      items.push(paramItem(nodeName, leaf.path, y));
      y += 1;
    }
  }
  return { items };
};

// The layout fitted to the workflow: gone values dropped, new values added at the bottom.
export const layoutForWorkflow = (layout: AppletLayout | undefined, block: WorkflowBlock | undefined): AppletLayout => {
  if (!layout) {
    return defaultLayout(block);
  }
  let items = layout.items.filter(item => {
    return item.kind !== AppletItemKind.Param || paramLeafOf(block, item.nodeName ?? '', item.path ?? '') !== undefined;
  });
  const droppedShown = layout.items.some(item => !item.hidden && !items.includes(item));
  if (droppedShown) {
    items = withEmptyRowsClosed({ items }).items;
  }
  const placedValues = new Set<string>();
  for (const item of items) {
    if (item.kind === AppletItemKind.Param) {
      placedValues.add(paramItemId(item.nodeName ?? '', item.path ?? ''));
    }
  }
  let y = bottomOf(items);
  for (const nodeName of parametersNodeNames(block)) {
    for (const leaf of leavesOfNode(block, nodeName)) {
      if (!placedValues.has(paramItemId(nodeName, leaf.path))) {
        items.push(paramItem(nodeName, leaf.path, y));
        y += 1;
      }
    }
  }
  return { items };
};

// The layout with the boxes placed where the grid put them.
export const withPlaces = (layout: AppletLayout, places: BoxPlace[]): AppletLayout => {
  const placeById: { [id: string]: BoxPlace } = {};
  for (const place of places) {
    placeById[place.id] = place;
  }
  const items = layout.items.map(item => {
    const place = placeById[item.id];
    if (!place) {
      return item;
    }
    return { ...item, x: place.x, y: place.y, w: place.w, h: place.h };
  });
  return { items };
};

// The places of the boxes that are shown, for the grid.
export const shownPlaces = (layout: AppletLayout): BoxPlace[] => {
  return layout.items.filter(item => !item.hidden).map(item => {
    return { id: item.id, x: item.x, y: item.y, w: item.w, h: item.h };
  });
};

// Closes the rows no shown box covers; hidden boxes keep their saved place.
const withEmptyRowsClosed = (layout: AppletLayout): AppletLayout => {
  return withPlaces(layout, closeEmptyRows(shownPlaces(layout)));
};

// A text is deleted; the title or a parameter is only hidden.
export const withItemRemoved = (layout: AppletLayout, id: string): AppletLayout => {
  const items: AppletLayoutItem[] = [];
  for (const item of layout.items) {
    if (item.id !== id) {
      items.push(item);
    } else if (item.kind !== AppletItemKind.Text) {
      items.push({ ...item, hidden: true });
    }
  }
  return withEmptyRowsClosed({ items });
};

// Opens count rows at row y; only shown boxes move.
const withRowsOpened = (layout: AppletLayout, y: number, count: number): AppletLayout => {
  return withPlaces(layout, openRows(shownPlaces(layout), y, count));
};

// A hidden box shown again, full width at row y.
export const withItemRestored = (layout: AppletLayout, id: string, y: number): AppletLayout => {
  const hidden = layout.items.find(item => item.id === id);
  if (!hidden) {
    return layout;
  }
  const opened = withRowsOpened(layout, y, hidden.h);
  const items = opened.items.map(item => {
    if (item.id !== id) {
      return item;
    }
    const restored: AppletLayoutItem = { ...item, x: 0, y, w: APPLET_GRID_COLS };
    delete restored.hidden;
    return restored;
  });
  return withEmptyRowsClosed({ items });
};

// A new empty text of normal size, full width at row y.
export const withNewText = (layout: AppletLayout, y: number): AppletLayout => {
  const usedIds = new Set(layout.items.map(item => item.id));
  let index = 1;
  while (usedIds.has(`text-${index}`)) {
    index += 1;
  }
  const text: AppletLayoutItem = {
    id: `text-${index}`,
    kind: AppletItemKind.Text,
    text: '',
    size: AppletTextSize.Normal,
    x: 0,
    y,
    w: APPLET_GRID_COLS,
    h: NEW_TEXT_HEIGHT,
  };
  const opened = withRowsOpened(layout, y, NEW_TEXT_HEIGHT);
  return withEmptyRowsClosed({ items: [...opened.items, text] });
};

// The layout with one text box's words and size set.
export const withText = (layout: AppletLayout, id: string, text: string, size: AppletTextSize): AppletLayout => {
  const items = layout.items.map(item => {
    if (item.id !== id) {
      return item;
    }
    return { ...item, text, size };
  });
  return { items };
};

// The layout with one parameter's label set; an empty label goes back to the parameter's own name.
export const withLabel = (layout: AppletLayout, id: string, label: string): AppletLayout => {
  const items = layout.items.map(item => {
    if (item.id !== id) {
      return item;
    }
    const labelled: AppletLayoutItem = { ...item, label };
    if (label === '') {
      delete labelled.label;
    }
    return labelled;
  });
  return { items };
};

// The label a parameter box shows: the author's label, else the parameter's own name.
export const shownParamLabel = (item: AppletLayoutItem, ownName: string) => {
  if (typeof item.label === 'string' && item.label !== '') {
    return item.label;
  }
  return ownName;
};

// The boxes the author hid.
export const hiddenItems = (layout: AppletLayout): AppletLayoutItem[] => {
  return layout.items.filter(item => item.hidden === true);
};

// The name of a box, for the Add menu.
export const itemLabel = (item: AppletLayoutItem, block: WorkflowBlock | undefined) => {
  if (item.kind === AppletItemKind.Title) {
    return 'Title';
  }
  if (item.kind === AppletItemKind.Param) {
    const leaf = paramLeafOf(block, item.nodeName ?? '', item.path ?? '');
    return `${item.nodeName} / ${leaf?.label ?? item.path}`;
  }
  return item.text || 'Text';
};
