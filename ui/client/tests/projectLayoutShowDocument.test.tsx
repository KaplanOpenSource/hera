import { act, cleanup, render, screen } from '@testing-library/react';
import { MemoryRouter } from 'react-router-dom';
import { afterEach, beforeAll, beforeEach, describe, expect, it, vi } from 'vitest';
import { ProjectLayout } from '../src/components/layout/ProjectLayout';
import { ProjectObj } from '../src/objects/ProjectObj';
import { ProjectDocument, WorkflowDesc } from '../src/shared/types';
import { useShowDocumentStore } from '../src/stores/useShowDocumentStore';

// The panels are not under test; only the tab strip is checked.
vi.mock('../src/components/layout/LayoutPanel', () => ({
  LayoutPanel: () => null,
}));

// flexlayout only draws tabs once it knows its size, which jsdom does not give it.
const LAYOUT_RECT = { x: 0, y: 0, width: 1200, height: 800, top: 0, left: 0, right: 1200, bottom: 800, toJSON: () => {} } as DOMRect;

beforeAll(() => {
  vi.spyOn(Element.prototype, 'getBoundingClientRect').mockReturnValue(LAYOUT_RECT);
  globalThis.ResizeObserver = class {
    constructor(private callback: ResizeObserverCallback) {}
    observe(target: Element) {
      this.callback([{ target, contentRect: LAYOUT_RECT } as ResizeObserverEntry], this as unknown as ResizeObserver);
    }
    unobserve() {}
    disconnect() {}
  } as unknown as typeof ResizeObserver;
});

const workflowDoc = (oid: string, name: string): ProjectDocument => ({
  _cls: 'Metadata.Simulations',
  _id: { $oid: oid },
  projectName: 'TestProject',
  desc: { datasourceName: name, workflow: { nodeList: [], nodes: {} } } as WorkflowDesc,
  type: 'hermesWorkflow',
  resource: '',
  dataFormat: 'JSON_dict',
});

const renderLayout = () => {
  const project = new ProjectObj({
    name: 'TestProject',
    documents: [workflowDoc('a', 'wfA'), workflowDoc('b', 'wfB')],
  });
  return render(
    <MemoryRouter>
      <ProjectLayout project={project} treeCollapsed={false} resetSignal={0} chatSignal={0} />
    </MemoryRouter>
  );
};

beforeEach(() => {
  useShowDocumentStore.setState({ request: null });
});

afterEach(() => {
  cleanup();
  useShowDocumentStore.setState({ request: null });
});

describe('ProjectLayout show document request', () => {
  it('opens the tab of the asked document', () => {
    renderLayout();
    expect(screen.queryAllByText('Canvas: wfB')).toHaveLength(0);

    act(() => {
      useShowDocumentStore.getState().showDocument('b');
    });

    expect(screen.queryAllByText('Canvas: wfB').length).toBeGreaterThan(0);
    expect(screen.queryAllByText('Canvas: wfA')).toHaveLength(0);
  });

  it('skips a document that is not in the project', () => {
    renderLayout();

    act(() => {
      useShowDocumentStore.getState().showDocument('missing');
    });

    expect(screen.queryAllByText(/^Canvas: /)).toHaveLength(0);
  });

  it('skips a request made before the layout mounted', () => {
    useShowDocumentStore.getState().showDocument('a');

    renderLayout();

    expect(screen.queryAllByText('Canvas: wfA')).toHaveLength(0);
  });
});
