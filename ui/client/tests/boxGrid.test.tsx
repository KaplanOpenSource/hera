import { describe, it, expect, vi, beforeAll, afterEach } from 'vitest';
import { render, screen, cleanup, act } from '@testing-library/react';
import type { ComponentProps } from 'react';
import type { GridLayout as RealGridLayout, Layout, LayoutItem } from 'react-grid-layout';
import { BoxGrid, BOX_GRID_GAP } from '../src/elements/boxGrid/BoxGrid';
import { BoxPlace } from '../src/elements/boxGrid/BoxPlace';

type GridProps = ComponentProps<typeof RealGridLayout>;

const captured: { props: GridProps | null } = { props: null };

vi.mock('react-grid-layout', async (importOriginal) => {
  const actual = await importOriginal<typeof import('react-grid-layout')>();
  const Captured = (props: GridProps) => {
    captured.props = props;
    return <actual.GridLayout {...props} />;
  };
  return { ...actual, GridLayout: Captured };
});

const ROW_HEIGHT = 48;

const boxes: BoxPlace[] = [
  { id: 'a', x: 0, y: 0, w: 6, h: 1 },
  { id: 'b', x: 6, y: 0, w: 6, h: 1 },
  { id: 'c', x: 0, y: 4, w: 12, h: 2 },
];

const renderBox = (id: string) => {
  return <span>box {id}</span>;
};

const gridItem = (id: string): HTMLElement => {
  const item = screen.getByText(`box ${id}`).closest('.react-grid-item');
  if (!(item instanceof HTMLElement)) {
    throw new Error(`no grid item for ${id}`);
  }
  return item;
};

const translateY = (element: HTMLElement): number => {
  const match = /translate\(([-\d.]+)px,\s*([-\d.]+)px\)/.exec(element.style.transform);
  if (!match) {
    throw new Error(`no translate in "${element.style.transform}"`);
  }
  return Number(match[2]);
};

const gridProps = (): GridProps => {
  if (!captured.props) {
    throw new Error('grid not rendered');
  }
  return captured.props;
};

const layoutOf = (places: BoxPlace[]): Layout => {
  return places.map((place) => {
    return { i: place.id, x: place.x, y: place.y, w: place.w, h: place.h };
  });
};

const fakeEvent = new MouseEvent('mousemove');

describe('BoxGrid', () => {
  beforeAll(() => {
    Object.defineProperty(HTMLElement.prototype, 'clientWidth', { configurable: true, get: () => 1200 });
  });

  afterEach(() => {
    cleanup();
    captured.props = null;
  });

  it('renders every box', () => {
    render(<BoxGrid boxes={boxes} editable={false} renderBox={renderBox} />);
    expect(screen.getByText('box a')).toBeTruthy();
    expect(screen.getByText('box b')).toBeTruthy();
    expect(screen.getByText('box c')).toBeTruthy();
  });

  it('has no drag and no resize handles when not editable', () => {
    const { container } = render(<BoxGrid boxes={boxes} editable={false} renderBox={renderBox} />);
    expect(gridItem('a').classList.contains('react-draggable')).toBe(false);
    expect(container.querySelectorAll('.react-resizable-handle').length).toBe(0);
  });

  it('can drag and has resize handles when editable', () => {
    const { container } = render(<BoxGrid boxes={boxes} editable={true} renderBox={renderBox} />);
    expect(gridItem('a').classList.contains('react-draggable')).toBe(true);
    expect(container.querySelectorAll('.react-resizable-handle').length).toBe(3);
  });

  it('shows a box in its saved row with empty rows above, without closing them', () => {
    render(<BoxGrid boxes={boxes} editable={true} renderBox={renderBox} rowHeight={ROW_HEIGHT} />);
    expect(translateY(gridItem('a'))).toBe(0);
    expect(translateY(gridItem('c'))).toBe(4 * (ROW_HEIGHT + BOX_GRID_GAP));
  });

  it('does not call onPlaces on mount', () => {
    const onPlaces = vi.fn();
    render(<BoxGrid boxes={boxes} editable={true} renderBox={renderBox} onPlaces={onPlaces} />);
    expect(onPlaces).not.toHaveBeenCalled();
  });

  it('applies the row rule on a finished drag and reports every place', () => {
    const onPlaces = vi.fn();
    render(<BoxGrid boxes={boxes} editable={true} renderBox={renderBox} onPlaces={onPlaces} />);
    const props = gridProps();
    const layout = layoutOf(boxes);
    const oldItem = layout[2];
    const droppedItem: LayoutItem = { ...oldItem, x: 5, y: 0 };
    act(() => {
      props.onDragStart?.(layout, oldItem, oldItem, null, fakeEvent, null);
    });
    const dragged = layout.map((item) => {
      if (item.i === 'c') {
        return droppedItem;
      }
      return item;
    });
    const preview = gridProps().compactor?.compact(dragged, 12);
    expect(preview?.map((item) => {
      return [item.i, item.x, item.w];
    })).toEqual([['a', 0, 4], ['b', 8, 4], ['c', 4, 4]]);
    act(() => {
      props.onDragStop?.(layout, oldItem, droppedItem, null, fakeEvent, null);
    });
    expect(onPlaces).toHaveBeenCalledTimes(1);
    expect(onPlaces).toHaveBeenCalledWith([
      { id: 'a', x: 0, y: 0, w: 4, h: 1 },
      { id: 'b', x: 8, y: 0, w: 4, h: 1 },
      { id: 'c', x: 4, y: 0, w: 4, h: 2 },
    ]);
  });

  it('pushes covered boxes down on a finished resize and closes empty rows', () => {
    const onPlaces = vi.fn();
    render(<BoxGrid boxes={boxes} editable={true} renderBox={renderBox} onPlaces={onPlaces} />);
    const props = gridProps();
    const layout = layoutOf(boxes);
    const resized: LayoutItem = { ...layout[0], w: 8 };
    act(() => {
      props.onResizeStart?.(layout, layout[0], layout[0], null, fakeEvent, null);
    });
    const preview = gridProps().compactor?.compact([resized, layout[1], layout[2]], 12);
    expect(preview?.map((item) => {
      return [item.i, item.y];
    })).toEqual([['a', 0], ['b', 1], ['c', 4]]);
    act(() => {
      props.onResizeStop?.(layout, layout[0], resized, null, fakeEvent, null);
    });
    expect(onPlaces).toHaveBeenCalledWith([
      { id: 'a', x: 0, y: 0, w: 8, h: 1 },
      { id: 'b', x: 6, y: 1, w: 6, h: 1 },
      { id: 'c', x: 0, y: 2, w: 12, h: 2 },
    ]);
  });

  it('closes the row a dropped box left, but not in the preview', () => {
    const onPlaces = vi.fn();
    const stacked: BoxPlace[] = [
      { id: 'a', x: 0, y: 0, w: 6, h: 1 },
      { id: 'b', x: 0, y: 1, w: 12, h: 1 },
      { id: 'c', x: 0, y: 2, w: 12, h: 1 },
    ];
    render(<BoxGrid boxes={stacked} editable={true} renderBox={renderBox} onPlaces={onPlaces} />);
    const props = gridProps();
    const layout = layoutOf(stacked);
    const droppedItem: LayoutItem = { ...layout[1], x: 6, y: 0, w: 12 };
    act(() => {
      props.onDragStart?.(layout, layout[1], layout[1], null, fakeEvent, null);
    });
    const preview = gridProps().compactor?.compact([layout[0], droppedItem, layout[2]], 12);
    expect(preview?.map((item) => {
      return [item.i, item.y];
    })).toEqual([['a', 0], ['b', 0], ['c', 2]]);
    act(() => {
      props.onDragStop?.(layout, layout[1], droppedItem, null, fakeEvent, null);
    });
    expect(onPlaces).toHaveBeenCalledWith([
      { id: 'a', x: 0, y: 0, w: 6, h: 1 },
      { id: 'b', x: 6, y: 0, w: 6, h: 1 },
      { id: 'c', x: 0, y: 1, w: 12, h: 1 },
    ]);
  });

  it('does not move boxes by itself outside a drag', () => {
    render(<BoxGrid boxes={boxes} editable={true} renderBox={renderBox} />);
    const layout = layoutOf(boxes);
    expect(gridProps().compactor?.compact(layout, 12)).toEqual(layout);
  });
});
