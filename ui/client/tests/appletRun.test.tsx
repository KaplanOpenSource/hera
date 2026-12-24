import { describe, it, expect, vi, beforeEach, afterEach } from 'vitest';
import { act, cleanup, fireEvent, render, screen, waitFor, within } from '@testing-library/react';
import { MemoryRouter, Route, Routes } from 'react-router-dom';
import { mockApiCall } from './helpers/mockApiCall';

vi.mock('../src/shared/baseurl', () => ({ BASEURL: 'http://test' }));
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

const mockPushError = vi.fn();
vi.mock('../src/io/snackbar', () => ({
  pushInfo: vi.fn(),
  pushError: (...args: any[]) => mockPushError(...args),
  pushRunning: () => 'key',
  dismiss: vi.fn(),
}));

const { AppletPage } = await import('../src/components/applet/AppletPage');
const { WorkflowRunPoller } = await import('../src/components/workflow/WorkflowRunPoller');
const { NO_PROJECT, useProjectStore } = await import('../src/stores/useProjectStore');
const { useViewSettingsStore } = await import('../src/stores/useViewSettingsStore');
const { useWorkflowRunStore } = await import('../src/stores/useWorkflowRunStore');

const WORKFLOW_ID = 'wf1';

const workflowDoc = (): any => {
  return {
    _cls: 'Simulations',
    _id: { $oid: WORKFLOW_ID },
    projectName: 'P',
    type: 'hermesWorkflow',
    resource: '',
    dataFormat: 'string',
    desc: {
      workflowName: 'Flow',
      workflow: {
        nodeList: ['Parameters'],
        nodes: {
          Parameters: {
            type: 'general.Parameters',
            Execution: { input_parameters: { OFversion: 'of10', cells: 64 } },
          },
        },
      },
    },
  };
};

let mocks: ReturnType<typeof mockApiCall>;

const setSaving = (value: boolean) => {
  useViewSettingsStore.getState().setViewSettings({ alwaysSaveBeforeRun: value });
};

const renderApplet = () => {
  return render(
    <MemoryRouter initialEntries={[`/P/applet/${WORKFLOW_ID}`]}>
      <WorkflowRunPoller />
      <Routes>
        <Route path="/:projectName/applet/:appletKey" element={<AppletPage />} />
      </Routes>
    </MemoryRouter>
  );
};

const inputOf = (label: string): HTMLInputElement => {
  const row = within(screen.getByRole('region', { name: 'Parameters' })).getByRole('group', { name: label });
  return row.querySelector('input') as HTMLInputElement;
};

const clickRun = async () => {
  await act(async () => {
    fireEvent.click(screen.getByRole('button', { name: /run the workflow/i }));
  });
};

// Every server call other than start and poll; a save would show up here.
const otherCalls = () => {
  const calls = [
    ...mocks.postBytes.mock.calls,
    ...mocks.postBytesForJson.mock.calls,
    ...mocks.postJsonLines.mock.calls,
    ...mocks.putJson.mock.calls,
    ...mocks.deleteJson.mock.calls,
    ...mocks.getBytes.mock.calls,
  ];
  for (const call of mocks.postJson.mock.calls) {
    if (call[0] !== '/start_workflow') {
      calls.push(call);
    }
  }
  for (const call of mocks.getJson.mock.calls) {
    if (!String(call[0]).startsWith('/workflow_status/')) {
      calls.push(call);
    }
  }
  return calls;
};

const expectEditedDocSent = () => {
  expect(mocks.postJson).toHaveBeenCalledTimes(1);
  const [path, body] = mocks.postJson.mock.calls[0];
  expect(path).toBe('/start_workflow');
  expect(body.projectName).toBe('P');
  expect(body.doc._id).toEqual({ $oid: WORKFLOW_ID });
  expect(body.doc.desc.workflowName).toBe('Flow');
  expect(body.doc.desc.workflow.nodes.Parameters.Execution.input_parameters).toEqual({ OFversion: 'of11', cells: 8 });
  expect(body.doc.desc.parameters.Parameters).toEqual({ OFversion: 'of11', cells: 8 });
};

beforeEach(() => {
  vi.clearAllMocks();
  mocks = mockApiCall();
  setSaving(false);
  useWorkflowRunStore.setState({ runs: {} });
  useProjectStore.setState({
    currProjectName: 'P',
    currProject: { name: 'P', documents: [workflowDoc()] },
    editedDocs: {},
  });
  mocks.postJson.mockResolvedValue({ token: 't1' });
  mocks.getJson.mockResolvedValue({ status: 'running', error: '', chunks: [] });
});

afterEach(() => {
  cleanup();
  useProjectStore.setState({ currProjectName: NO_PROJECT, currProject: null, editedDocs: {} });
});

describe('AppletPage run', () => {
  it('runs the edited document and saves nothing', async () => {
    renderApplet();
    fireEvent.change(inputOf('O Fversion'), { target: { value: 'of11' } });
    fireEvent.change(inputOf('Cells'), { target: { value: '8' } });

    await clickRun();

    await waitFor(() => expect(mocks.postJson).toHaveBeenCalled());
    expectEditedDocSent();
    expect(otherCalls()).toEqual([]);
    expect(useProjectStore.getState().editedDocs).toEqual({});
    expect(useWorkflowRunStore.getState().runs.Flow?.token).toBe('t1');
  });

  it('runs and saves nothing when "always save before run" is on', async () => {
    setSaving(true);
    renderApplet();
    fireEvent.change(inputOf('O Fversion'), { target: { value: 'of11' } });
    fireEvent.change(inputOf('Cells'), { target: { value: '8' } });

    await clickRun();

    await waitFor(() => expect(mocks.postJson).toHaveBeenCalled());
    expectEditedDocSent();
    expect(otherCalls()).toEqual([]);
    expect(useProjectStore.getState().editedDocs).toEqual({});
    expect(screen.queryByTestId('SaveIcon')).toBeNull();
  });

  it('offers no save in the right-click menu', () => {
    setSaving(true);
    renderApplet();

    fireEvent.contextMenu(screen.getByRole('button', { name: /run the workflow/i }));

    expect(screen.getByText('Run as shown')).toBeTruthy();
    expect(screen.queryByText('Run with save')).toBeNull();
    expect(screen.queryByText(/auto save before run/i)).toBeNull();
  });

  it('shows the busy message when the server runs another workflow', async () => {
    mocks.postJson.mockResolvedValueOnce({ status: 'busy' });
    renderApplet();

    await clickRun();

    await waitFor(() => {
      expect(mockPushError).toHaveBeenCalledWith(expect.stringContaining('busy'));
    });
    expect(useWorkflowRunStore.getState().runs.Flow).toBeUndefined();
    expect(screen.getByText('No run yet.')).toBeTruthy();
  });

  it('shows the chunks of the run in the log', async () => {
    mocks.getJson.mockResolvedValueOnce({
      status: 'done',
      error: '',
      chunks: [{ name: 'SayHello_0', text: 'hello from the applet run\n' }],
    });
    renderApplet();
    expect(screen.getByText('No run yet.')).toBeTruthy();

    await clickRun();

    await waitFor(() => {
      expect(mocks.getJson).toHaveBeenCalledWith('/workflow_status/t1', {}, { label: 'poll workflow', silent: true });
      expect(screen.getByText(/hello from the applet run/)).toBeTruthy();
    });
    expect(screen.queryByText('No run yet.')).toBeNull();
  });
});
