import { describe, it, expect, vi, beforeEach, afterEach } from 'vitest';
import { act, cleanup, fireEvent, screen } from '@testing-library/react';
import { APPLET_GRID_COLS, APPLET_ROW_HEIGHT, AppletItemKind } from '../src/components/applet/layout/AppletLayout';
import { box, closeProject, lastLayout, openProject, PARAM_ID, renderEditor, WORKFLOW_ID } from './helpers/appletLayoutEditor';

// The real box grid, with its last props kept so a test can report new places by hand.
const grid = vi.hoisted(() => ({ props: undefined as any }));
vi.mock('../src/elements/boxGrid/BoxGrid', async (importOriginal) => {
  const actual = await importOriginal<typeof import('../src/elements/boxGrid/BoxGrid')>();
  const Captured = (props: any) => {
    grid.props = props;
    return <actual.BoxGrid {...props} />;
  };
  return { ...actual, BoxGrid: Captured };
});

beforeEach(() => {
  openProject();
});

afterEach(() => {
  cleanup();
  closeProject();
});

describe('AppletLayoutEditor', () => {
  it('starts from the default layout and writes nothing on mount', () => {
    const onWrite = renderEditor();

    expect(screen.getByRole('heading', { name: 'My applet' })).toBeTruthy();
    expect(box('heading:Parameters').getByText('Parameters')).toBeTruthy();
    expect(screen.getByDisplayValue('of10')).toBeTruthy();
    expect(onWrite).not.toHaveBeenCalled();
  });

  it('shows a parameter as its real row that cannot be typed in', () => {
    const onWrite = renderEditor();
    const value = box(PARAM_ID).getByDisplayValue('of10') as HTMLInputElement;

    expect(value.disabled).toBe(false);
    expect(box(PARAM_ID).getByRole('group', { name: 'O Fversion' })).toBeTruthy();
    const shield = value.closest('[inert]') as HTMLElement;
    expect(shield).toBeTruthy();
    expect(shield.style.pointerEvents).toBe('none');

    fireEvent.change(value, { target: { value: 'of12' } });

    expect(onWrite).not.toHaveBeenCalled();
    expect(screen.getByDisplayValue('of10')).toBeTruthy();
  });

  it('writes nothing on mount for a saved layout the grid would pack', () => {
    const onWrite = renderEditor({
      items: [{ id: 'title', kind: AppletItemKind.Title, x: 0, y: 5, w: 6, h: 1 }],
    });

    expect(screen.getByRole('heading', { name: 'My applet' })).toBeTruthy();
    expect(onWrite).not.toHaveBeenCalled();
  });

  it('hides a parameter with its X', () => {
    const onWrite = renderEditor();

    fireEvent.click(box(PARAM_ID).getByRole('button', { name: 'Hide' }));

    expect(lastLayout(onWrite).items.find(item => item.id === PARAM_ID)?.hidden).toBe(true);
    expect(screen.queryByDisplayValue('of10')).toBeNull();
  });

  it('deletes a text with its X', () => {
    const onWrite = renderEditor();

    fireEvent.click(box('heading:Parameters').getByRole('button', { name: 'Remove' }));

    expect(lastLayout(onWrite).items.map(item => item.id)).toEqual(['title', PARAM_ID]);
    expect(screen.queryByTestId('applet-item-heading:Parameters')).toBeNull();
  });

  it('brings a hidden parameter back and adds a text from the Add menu', () => {
    const onWrite = renderEditor();
    fireEvent.click(box(PARAM_ID).getByRole('button', { name: 'Hide' }));

    fireEvent.click(screen.getByRole('button', { name: 'Add' }));
    fireEvent.click(screen.getByRole('menuitem', { name: 'Parameters / O Fversion' }));

    expect(lastLayout(onWrite).items.find(item => item.id === PARAM_ID)?.hidden).toBeUndefined();
    expect(screen.getByDisplayValue('of10')).toBeTruthy();

    fireEvent.click(screen.getByRole('button', { name: 'Add' }));
    fireEvent.click(screen.getByRole('menuitem', { name: 'Text' }));

    expect(lastLayout(onWrite).items.map(item => item.id)).toContain('text-1');
    expect(screen.getByTestId('applet-item-text-1')).toBeTruthy();
  });

  it('removes the layout with Reset layout', () => {
    const onWrite = renderEditor({
      items: [{ id: 'title', kind: AppletItemKind.Title, x: 0, y: 0, w: 6, h: 1 }],
    });

    fireEvent.click(screen.getByRole('button', { name: 'Reset layout' }));

    expect(onWrite).toHaveBeenCalledTimes(1);
    expect(onWrite.mock.calls[0][0]).toEqual({ datasourceName: 'My applet', workflowDocId: WORKFLOW_ID });
    expect((screen.getByRole('button', { name: 'Reset layout' }) as HTMLButtonElement).disabled).toBe(true);
  });

  it('says when the workflow is gone', () => {
    renderEditor(undefined, 'gone');

    expect(screen.getByText('The workflow was not found')).toBeTruthy();
    expect(screen.queryByTestId('applet-item-title')).toBeNull();
  });

  it('gives the grid the applet columns, row height and editable', () => {
    renderEditor();

    expect(grid.props).toMatchObject({ editable: true, cols: APPLET_GRID_COLS, rowHeight: APPLET_ROW_HEIGHT });
  });

  it('gives the grid only the shown boxes and keeps a hidden one in its saved place', () => {
    const onWrite = renderEditor({
      items: [
        { id: 'title', kind: AppletItemKind.Title, x: 0, y: 0, w: 6, h: 1 },
        { id: PARAM_ID, kind: AppletItemKind.Param, nodeName: 'Parameters', path: 'OFversion', x: 2, y: 3, w: 4, h: 1, hidden: true },
      ],
    });
    expect(grid.props.boxes).toEqual([{ id: 'title', x: 0, y: 0, w: 6, h: 1 }]);

    act(() => {
      grid.props.onPlaces([{ id: 'title', x: 6, y: 0, w: 6, h: 1 }]);
    });

    expect(lastLayout(onWrite).items).toEqual([
      { id: 'title', kind: AppletItemKind.Title, x: 6, y: 0, w: 6, h: 1 },
      { id: PARAM_ID, kind: AppletItemKind.Param, nodeName: 'Parameters', path: 'OFversion', x: 2, y: 3, w: 4, h: 1, hidden: true },
    ]);
  });

  it('writes the places of a finished drag, and nothing when no box moved', () => {
    const onWrite = renderEditor();
    const places = grid.props.boxes.map((place: any) => ({ ...place }));

    act(() => {
      grid.props.onPlaces(places);
    });
    expect(onWrite).not.toHaveBeenCalled();

    places[0] = { ...places[0], x: 3, w: 6 };
    act(() => {
      grid.props.onPlaces(places);
    });
    expect(lastLayout(onWrite).items[0]).toMatchObject({ id: 'title', x: 3, w: 6 });
  });

  it('writes the places of a finished resize', () => {
    const onWrite = renderEditor();
    const places = grid.props.boxes.map((place: any) => ({ ...place }));
    places[2] = { ...places[2], h: 2 };

    act(() => {
      grid.props.onPlaces(places);
    });

    expect(lastLayout(onWrite).items[2]).toMatchObject({ id: PARAM_ID, h: 2 });
  });
});
