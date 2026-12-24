import { describe, it, expect, vi, beforeAll, afterEach } from 'vitest';
import { render, screen, cleanup, act, fireEvent } from '@testing-library/react';
import type { ComponentProps } from 'react';
import type { GridLayout as RealGridLayout, LayoutItem } from 'react-grid-layout';
import { BoxGrid, BOX_GRID_GAP } from '../src/elements/boxGrid/BoxGrid';
import { BoxPlace } from '../src/elements/boxGrid/BoxPlace';
import { keepEmotionCss } from './helpers/emotionCss';

// This file checks zone positions, so it needs the CSS.
keepEmotionCss();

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

// Rows 0 and 1 hold boxes; the tall box covers rows 2 and 3.
const boxes: BoxPlace[] = [
  { id: 'a', x: 0, y: 0, w: 6, h: 1 },
  { id: 'b', x: 6, y: 0, w: 6, h: 1 },
  { id: 'c', x: 0, y: 1, w: 12, h: 1 },
  { id: 'tall', x: 0, y: 2, w: 6, h: 2 },
  { id: 'side', x: 6, y: 2, w: 6, h: 1 },
];

const renderBox = (id: string) => {
  return <span>box {id}</span>;
};

const plusButtons = () => {
  return screen.queryAllByRole('button', { name: 'Add here' });
};

const fakeEvent = new MouseEvent('mousemove');

describe('BoxGrid insert zones', () => {
  beforeAll(() => {
    Object.defineProperty(HTMLElement.prototype, 'clientWidth', { configurable: true, get: () => 1200 });
  });

  afterEach(() => {
    cleanup();
    captured.props = null;
  });

  it('has no zones when not editable, even with onInsertAt', () => {
    render(<BoxGrid boxes={boxes} editable={false} renderBox={renderBox} onInsertAt={vi.fn()} />);
    expect(plusButtons().length).toBe(0);
  });

  it('has no zones when editable without onInsertAt', () => {
    render(<BoxGrid boxes={boxes} editable={true} renderBox={renderBox} />);
    expect(plusButtons().length).toBe(0);
  });

  it('has a "+" above, between and below the rows, but none inside the tall box', () => {
    render(<BoxGrid boxes={boxes} editable={true} renderBox={renderBox} onInsertAt={vi.fn()} />);
    expect(plusButtons().length).toBe(4);
    expect(screen.getByTestId('box-grid-insert-0')).toBeTruthy();
    expect(screen.getByTestId('box-grid-insert-1')).toBeTruthy();
    expect(screen.getByTestId('box-grid-insert-2')).toBeTruthy();
    expect(screen.queryByTestId('box-grid-insert-3')).toBeNull();
    expect(screen.getByTestId('box-grid-insert-4')).toBeTruthy();
  });

  it('puts each zone over the gap above its row, reaching 3 pixels into both rows', () => {
    render(<BoxGrid boxes={boxes} editable={true} renderBox={renderBox} rowHeight={ROW_HEIGHT} onInsertAt={vi.fn()} />);
    const zone = screen.getByTestId('box-grid-insert-2');
    expect(getComputedStyle(zone).top).toBe(`${2 * (ROW_HEIGHT + BOX_GRID_GAP) - 3}px`);
    expect(getComputedStyle(zone).height).toBe(`${BOX_GRID_GAP + 6}px`);
  });

  it('reports the row and the button on a click', () => {
    const onInsertAt = vi.fn();
    render(<BoxGrid boxes={boxes} editable={true} renderBox={renderBox} onInsertAt={onInsertAt} />);
    const button = plusButtons()[2];

    fireEvent.click(button);

    expect(onInsertAt).toHaveBeenCalledTimes(1);
    expect(onInsertAt).toHaveBeenCalledWith(2, button);
  });

  it('reports the row below the last box', () => {
    const onInsertAt = vi.fn();
    render(<BoxGrid boxes={boxes} editable={true} renderBox={renderBox} onInsertAt={onInsertAt} />);

    fireEvent.click(plusButtons()[3]);

    expect(onInsertAt.mock.calls[0][0]).toBe(4);
  });

  it('has one "+" at row 0 when there are no boxes', () => {
    const onInsertAt = vi.fn();
    render(<BoxGrid boxes={[]} editable={true} renderBox={renderBox} onInsertAt={onInsertAt} />);
    expect(plusButtons().length).toBe(1);

    fireEvent.click(plusButtons()[0]);

    expect(onInsertAt.mock.calls[0][0]).toBe(0);
  });

  it('hides the zones while a box is dragged', () => {
    render(<BoxGrid boxes={boxes} editable={true} renderBox={renderBox} onInsertAt={vi.fn()} />);
    const item: LayoutItem = { i: 'a', x: 0, y: 0, w: 6, h: 1 };

    act(() => {
      captured.props?.onDragStart?.([item], item, item, null, fakeEvent, null);
    });
    expect(plusButtons().length).toBe(0);

    act(() => {
      captured.props?.onDragStop?.([item], item, item, null, fakeEvent, null);
    });
    expect(plusButtons().length).toBe(4);
  });

  it('shows an add button below the grid that reports the row after the last one', () => {
    const onInsertAt = vi.fn();
    render(<BoxGrid boxes={boxes} editable={true} renderBox={renderBox} onInsertAt={onInsertAt} />);
    const lastPlus = plusButtons()[plusButtons().length - 1];
    fireEvent.click(lastPlus);
    const lastRow = onInsertAt.mock.calls[0][0];

    const button = screen.getByRole('button', { name: 'Add at the end' });
    fireEvent.click(button);

    expect(onInsertAt.mock.calls[1][0]).toBe(lastRow);
    expect(onInsertAt.mock.calls[1][1]).toBe(button);
  });

  it('has no add button when it cannot be edited', () => {
    render(<BoxGrid boxes={boxes} editable={false} renderBox={renderBox} onInsertAt={vi.fn()} />);

    expect(screen.queryByRole('button', { name: 'Add at the end' })).toBeNull();
  });
});
