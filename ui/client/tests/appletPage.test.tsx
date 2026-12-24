import { describe, it, expect, vi, beforeEach, afterEach } from 'vitest';
import { act, fireEvent, render, screen, cleanup } from '@testing-library/react';
import { MemoryRouter, Route, Routes } from 'react-router-dom';
import { AppletPage } from '../src/components/applet/AppletPage';
import { NO_PROJECT, useProjectStore } from '../src/stores/useProjectStore';
import { useProjectListStore } from '../src/stores/useProjectListStore';

vi.mock('../src/io/FetchProjects', () => ({
  FetchProjects: () => null,
}));

// The applet shows the graph; stub it and the node catalog, so no React Flow and no fetch.
vi.mock('../src/components/workflow/useNodeCatalog', () => ({
  useNodeCatalog: (selector: (state: { catalog: unknown[] }) => unknown) => selector({ catalog: [] }),
  NodeCatalogReader: () => null,
}));
vi.mock('../src/components/workflow/WorkflowGraph', () => ({
  WorkflowGraphWrapper: () => null,
}));

const WORKFLOW_ID = 'wf1';
const PLAIN_ID = 'plain1';

const workflowDoc = (workflowName: string): any => {
  return {
    _cls: 'Simulations',
    _id: { $oid: WORKFLOW_ID },
    projectName: 'P',
    type: 'hermesWorkflow',
    resource: '',
    dataFormat: 'string',
    desc: {
      workflowName,
      workflow: {
        nodeList: ['Parameters'],
        nodes: {
          Parameters: { type: 'general.Parameters', Execution: { input_parameters: { OFversion: 'of10' } } },
        },
      },
    },
  };
};

const PLAIN_DOC: any = {
  _cls: 'Measurements',
  _id: { $oid: PLAIN_ID },
  projectName: 'P',
  type: 'ToolkitDataSource',
  resource: '/data/file.parquet',
  dataFormat: 'parquet',
  desc: { datasourceName: 'Stations' },
};

const APPLET_ID = 'applet1';

const appletDoc = (name: string, workflowDocId: string, layout?: any): any => {
  return {
    _cls: 'Simulations',
    _id: { $oid: APPLET_ID },
    projectName: 'P',
    type: 'hermesApplet',
    resource: '',
    dataFormat: 'string',
    desc: { datasourceName: name, workflowDocId, layout },
  };
};

const LAYOUT = {
  items: [
    { id: 'title', kind: 'title', x: 0, y: 0, w: 12, h: 1 },
    { id: 'note', kind: 'text', text: 'Read me first', size: 'small', x: 0, y: 1, w: 12, h: 1 },
    { id: 'p', kind: 'param', nodeName: 'Parameters', path: 'OFversion', x: 0, y: 2, w: 6, h: 1 },
  ],
};

const loadProject =(name: string, documents: any[]) => {
  useProjectStore.setState({ currProjectName: name, currProject: { name, documents } });
};

const renderApplet = (path: string) => {
  return render(
    <MemoryRouter initialEntries={[path]}>
      <Routes>
        <Route path="/:projectName/applet/:appletKey" element={<AppletPage />} />
      </Routes>
    </MemoryRouter>
  );
};

beforeEach(() => {
  useProjectStore.setState({ currProjectName: NO_PROJECT, currProject: null, editedDocs: {} });
  useProjectListStore.setState({ projectNames: [] });
});

afterEach(() => {
  cleanup();
});

describe('AppletPage', () => {
  it('says it is loading while no project is loaded', () => {
    renderApplet(`/P/applet/${WORKFLOW_ID}`);

    expect(screen.getByText('Loading applet…')).toBeTruthy();
  });

  it('says it is loading while the project of the address is on its way', () => {
    useProjectListStore.setState({ projectNames: [{ name: 'Other' }, { name: 'P' }] as any });
    loadProject('Other', []);

    renderApplet(`/P/applet/${WORKFLOW_ID}`);

    expect(screen.getByText('Loading applet…')).toBeTruthy();
  });

  it('says the project was not found when another project is loaded', () => {
    useProjectListStore.setState({ projectNames: [{ name: 'Other' }] as any });
    loadProject('Other', [workflowDoc('Flow')]);

    renderApplet(`/P/applet/${WORKFLOW_ID}`);

    expect(screen.getByText('Project not found')).toBeTruthy();
    expect(screen.queryByText('Flow')).toBeNull();
  });

  it('says the workflow was not found when the project has no such document', () => {
    loadProject('P', [PLAIN_DOC]);

    renderApplet('/P/applet/missing');

    expect(screen.getByText('Workflow not found')).toBeTruthy();
  });

  it('says the document is not a workflow', () => {
    loadProject('P', [PLAIN_DOC]);

    renderApplet(`/P/applet/${PLAIN_ID}`);

    expect(screen.getByText('This document is not a workflow')).toBeTruthy();
  });

  it('shows the workflow name', () => {
    loadProject('P', [PLAIN_DOC, workflowDoc('Flow')]);

    renderApplet(`/P/applet/${WORKFLOW_ID}`);

    expect(screen.getByText('Flow')).toBeTruthy();
    expect(screen.queryByText('Loading applet…')).toBeNull();
  });

  it('keeps its own copy of the workflow when the project is reloaded', () => {
    loadProject('P', [workflowDoc('Flow')]);
    renderApplet(`/P/applet/${WORKFLOW_ID}`);
    expect(screen.getByText('Flow')).toBeTruthy();

    act(() => {
      loadProject('P', [workflowDoc('Changed on the server')]);
    });

    expect(screen.getByText('Flow')).toBeTruthy();
    expect(screen.queryByText('Changed on the server')).toBeNull();
  });

  it('keeps typed values when the project is reloaded', () => {
    loadProject('P', [workflowDoc('Flow')]);
    renderApplet(`/P/applet/${WORKFLOW_ID}`);
    fireEvent.change(screen.getByDisplayValue('of10'), { target: { value: 'of11' } });
    expect(screen.getByDisplayValue('of11')).toBeTruthy();

    act(() => {
      loadProject('P', [workflowDoc('Flow')]);
    });

    expect(screen.getByDisplayValue('of11')).toBeTruthy();
    expect(screen.queryByDisplayValue('of10')).toBeNull();
  });

  it('shows the linked workflow with the applet name as title for an applet id', () => {
    loadProject('P', [workflowDoc('Flow'), appletDoc('My applet', WORKFLOW_ID)]);

    renderApplet(`/P/applet/${APPLET_ID}`);

    expect(screen.getByText('My applet')).toBeTruthy();
    expect(screen.getByDisplayValue('of10')).toBeTruthy();
  });

  it('shows the applet for an applet name address', () => {
    loadProject('P', [workflowDoc('Flow'), appletDoc('My applet', WORKFLOW_ID)]);

    renderApplet('/P/applet/My%20applet');

    expect(screen.getByRole('heading', { name: 'My applet' })).toBeTruthy();
    expect(screen.getByDisplayValue('of10')).toBeTruthy();
  });

  it('says the workflow was not found for an applet whose workflow is gone', () => {
    loadProject('P', [appletDoc('My applet', 'gone')]);

    renderApplet(`/P/applet/${APPLET_ID}`);

    expect(screen.getByText('Workflow not found')).toBeTruthy();
  });

  it('does not put edits in the project store', () => {
    loadProject('P', [workflowDoc('Flow')]);

    renderApplet(`/P/applet/${WORKFLOW_ID}`);

    expect(screen.getByText('Flow')).toBeTruthy();
    expect(useProjectStore.getState().editedDocs).toEqual({});
  });

  it('shows the layout of an applet that has one', () => {
    loadProject('P', [workflowDoc('Flow'), appletDoc('My applet', WORKFLOW_ID, LAYOUT)]);

    const { container } = renderApplet(`/P/applet/${APPLET_ID}`);

    expect(screen.getByRole('heading', { name: 'My applet' })).toBeTruthy();
    expect(screen.getByText('Read me first')).toBeTruthy();
    expect(screen.getByDisplayValue('of10')).toBeTruthy();
    expect(container.querySelector('.react-grid-layout')).not.toBeNull();
    // The plain form's per-node section is not there.
    expect(screen.queryByRole('region', { name: 'Parameters' })).toBeNull();
  });

  it('shows an applet with no layout as the plain form', () => {
    loadProject('P', [workflowDoc('Flow'), appletDoc('My applet', WORKFLOW_ID)]);

    const { container } = renderApplet(`/P/applet/${APPLET_ID}`);

    expect(screen.getByRole('heading', { name: 'My applet' })).toBeTruthy();
    expect(screen.getByRole('region', { name: 'Parameters' })).toBeTruthy();
    expect(container.querySelector('.react-grid-layout')).toBeNull();
  });

  it('shows the default applet as the plain form', () => {
    loadProject('P', [workflowDoc('Flow'), appletDoc('My applet', WORKFLOW_ID, LAYOUT)]);

    const { container } = renderApplet(`/P/applet/${WORKFLOW_ID}`);

    expect(screen.getByRole('heading', { name: 'Flow' })).toBeTruthy();
    expect(screen.getByRole('region', { name: 'Parameters' })).toBeTruthy();
    expect(screen.queryByText('Read me first')).toBeNull();
    expect(container.querySelector('.react-grid-layout')).toBeNull();
  });
});
