import { describe, it, expect, vi, beforeEach, afterEach } from 'vitest';
import { act, cleanup, fireEvent, screen } from '@testing-library/react';
import { box, closeProject, lastLayout, openProject, PARAM_ID, renderEditor } from './helpers/appletLayoutEditor';

// The real box grid, with its last props kept so a test can call onInsertAt by hand.
const grid = vi.hoisted(() => ({ props: undefined as any }));
vi.mock('../src/elements/boxGrid/BoxGrid', async (importOriginal) => {
  const actual = await importOriginal<typeof import('../src/elements/boxGrid/BoxGrid')>();
  const Captured = (props: any) => {
    grid.props = props;
    return <actual.BoxGrid {...props} />;
  };
  return { ...actual, BoxGrid: Captured };
});

// Asks the editor to add at row y, as a click on a "+" of the grid does.
const insertAt = (y: number) => {
  const anchor = document.createElement('button');
  document.body.appendChild(anchor);
  act(() => {
    grid.props.onInsertAt(y, anchor);
  });
};

const rowsOf = (onWrite: ReturnType<typeof vi.fn>) => {
  return lastLayout(onWrite).items.filter(item => !item.hidden).map(item => [item.id, item.y]);
};

beforeEach(() => {
  openProject();
});

afterEach(() => {
  cleanup();
  closeProject();
  document.body.innerHTML = '';
});

describe('AppletLayoutEditor "+" between rows', () => {
  it('has no Add button in the toolbar, only Reset layout', () => {
    renderEditor();

    expect(screen.queryByRole('button', { name: 'Add' })).toBeNull();
    expect(screen.getByRole('button', { name: 'Reset layout' })).toBeTruthy();
    expect(typeof grid.props.onInsertAt).toBe('function');
  });

  it('opens the add menu at a "+" with Text and the hidden boxes', () => {
    const onWrite = renderEditor();
    fireEvent.click(box(PARAM_ID).getByRole('button', { name: 'Hide' }));
    onWrite.mockClear();

    insertAt(1);

    expect(screen.getByRole('menuitem', { name: 'Text' })).toBeTruthy();
    expect(screen.getByRole('menuitem', { name: 'Parameters / O Fversion' })).toBeTruthy();
    expect(onWrite).not.toHaveBeenCalled();
  });

  it('adds a text at that row and moves the rows below down', () => {
    const onWrite = renderEditor();

    insertAt(1);
    fireEvent.click(screen.getByRole('menuitem', { name: 'Text' }));

    expect(rowsOf(onWrite)).toEqual([['title', 0], ['heading:Parameters', 3], [PARAM_ID, 4], ['text-1', 1]]);
    expect(lastLayout(onWrite).items[3]).toMatchObject({ x: 0, w: 12, h: 2 });
    expect(screen.getByTestId('applet-item-text-1')).toBeTruthy();
    expect(screen.queryByRole('menu')).toBeNull();
  });

  it('brings a hidden box back at that row', () => {
    const onWrite = renderEditor();
    fireEvent.click(box(PARAM_ID).getByRole('button', { name: 'Hide' }));

    insertAt(1);
    fireEvent.click(screen.getByRole('menuitem', { name: 'Parameters / O Fversion' }));

    expect(lastLayout(onWrite).items.find(item => item.id === PARAM_ID)?.hidden).toBeUndefined();
    expect(rowsOf(onWrite)).toEqual([['title', 0], ['heading:Parameters', 2], [PARAM_ID, 1]]);
    expect(screen.getByDisplayValue('of10')).toBeTruthy();
  });

  it('writes nothing when the menu is closed without a choice', () => {
    const onWrite = renderEditor();

    insertAt(0);
    fireEvent.keyDown(screen.getByRole('menu'), { key: 'Escape' });

    expect(onWrite).not.toHaveBeenCalled();
  });
});
