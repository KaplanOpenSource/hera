import { describe, it, expect, afterEach, beforeEach, vi } from 'vitest';
import { render, screen, cleanup, fireEvent, act, waitFor } from '@testing-library/react';
import { MemoryRouter } from 'react-router-dom';
import { Actions } from 'flexlayout-react';
import { Dashboard } from '../src/Dashboard';
import { LayoutModel, TREE_TAB_ID } from '../src/components/layout/LayoutModel';
import { useExplorerPanelStore } from '../src/stores/useExplorerPanelStore';
import { useProjectStore } from '../src/stores/useProjectStore';
import { fakeLayoutSize } from './helpers/chatLayout';
import { mockApiCall } from './helpers/mockApiCall';

const COLLAPSE = 'Collapse workspace explorer';
const EXPAND = 'Expand workspace explorer';

vi.mock('../src/io/FetchProjects', () => ({ FetchProjects: () => null }));
vi.mock('../src/io/ProjectAutoReload', () => ({ ProjectAutoReload: () => null }));
vi.mock('../src/components/header/PageTitle', () => ({ PageTitle: () => null }));
vi.mock('../src/components/header/ProjectChooser', () => ({ ProjectChooser: () => null }));
vi.mock('../src/components/header/ProjectMenuButton', () => ({ ProjectMenuButton: () => null }));
vi.mock('../src/components/header/ManageProjectsButton', () => ({ ManageProjectsButton: () => null }));
// The panels are not under test; only the separator is.
vi.mock('../src/components/layout/LayoutPanel', () => ({ LayoutPanel: () => null }));

// Renders the page and hands back the layout model in use.
const renderDashboard = async () => {
  const create = vi.spyOn(LayoutModel, 'create');
  render(
    <MemoryRouter>
      <Dashboard />
    </MemoryRouter>
  );
  await screen.findByLabelText(COLLAPSE);
  return () => create.mock.results[create.mock.results.length - 1].value as LayoutModel;
};

const press = async (label: string) => {
  await act(async () => { fireEvent.click(screen.getByLabelText(label)); });
};

const separatorOf = (label: string) => {
  return screen.getByLabelText(label).closest('[role="separator"]') as HTMLElement;
};

const startedDrag = () => {
  return document.querySelector('.flexlayout__splitter_drag') !== null;
};

// What letting go of the splitter does.
const dragSplitter = async (layout: LayoutModel, weights: number[]) => {
  const rowId = layout.getTab(TREE_TAB_ID)!.getParent()!.getParent()!.getId();
  await act(async () => {
    layout.model.doAction(Actions.adjustWeights(rowId, weights));
  });
};

describe('folding the workspace explorer', () => {
  beforeEach(() => {
    fakeLayoutSize();
    mockApiCall();
    useExplorerPanelStore.setState({ treeCollapsed: false });
    useProjectStore.setState({ currProject: { name: 'TestProject', documents: [] } });
  });

  afterEach(() => {
    cleanup();
    vi.restoreAllMocks();
    useExplorerPanelStore.setState({ treeCollapsed: false });
    useProjectStore.setState({ currProject: null });
  });

  it('folds and unfolds from the button on the first separator', async () => {
    const layout = await renderDashboard();
    expect(separatorOf(COLLAPSE).getAttribute('data-layout-path')).toBe('/s0');

    await press(COLLAPSE);
    expect(layout().isTreeVisible()).toBe(false);

    await press(EXPAND);
    expect(layout().isTreeVisible()).toBe(true);
    expect(screen.getByLabelText(COLLAPSE)).toBeDefined();
  });

  it('does not start a drag or cancel a touch when pressed', async () => {
    await renderDashboard();
    const button = screen.getByLabelText(COLLAPSE);

    fireEvent.pointerDown(button);
    expect(startedDrag()).toBe(false);
    expect(fireEvent.touchStart(button)).toBe(true);

    // The rest of the separator still takes both.
    expect(fireEvent.touchStart(separatorOf(COLLAPSE))).toBe(false);
    fireEvent.pointerDown(separatorOf(COLLAPSE));
    expect(startedDrag()).toBe(true);
    fireEvent.pointerUp(document);
  });

  it('is only on the separator beside the explorer', async () => {
    const layout = await renderDashboard();

    await act(async () => {
      layout().openOrSelectTab({ type: 'tab', id: 'details:a', name: 'a', component: 'details' }, undefined);
      layout().openOrFocusCanvasTab('a', 'A');
      layout().openOrFocusOutputTab('A');
    });

    expect(screen.getAllByRole('separator').length).toBeGreaterThan(1);
    expect(screen.getAllByLabelText(COLLAPSE)).toHaveLength(1);
    expect(separatorOf(COLLAPSE).getAttribute('data-layout-path')).toBe('/s0');
  });

  it('unfolds on "Reset panel layout" and stays on the separator', async () => {
    const layout = await renderDashboard();
    await press(COLLAPSE);

    fireEvent.click(screen.getByTestId('ViewQuiltIcon').closest('button')!);

    await waitFor(() => expect(separatorOf(COLLAPSE)).not.toBeNull());
    expect(layout().isTreeVisible()).toBe(true);
  });

  it('follows a drag that opens the folded panel, keeping that width', async () => {
    const layout = await renderDashboard();
    await press(COLLAPSE);

    await dragSplitter(layout(), [40, 60]);

    expect(screen.getByLabelText(COLLAPSE)).toBeDefined();
    const tabset = layout().getTab(TREE_TAB_ID)!.getParent()!.toJson() as { weight: number };
    expect(tabset.weight).toBe(40);
  });

  it('follows a drag that shuts the panel', async () => {
    const layout = await renderDashboard();

    await dragSplitter(layout(), [0.07, 99.93]);
    await press(EXPAND);

    expect(layout().isTreeVisible()).toBe(true);
  });
});
