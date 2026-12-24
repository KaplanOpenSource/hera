import { describe, it, expect, vi, beforeEach, afterEach } from 'vitest';
import { render, screen, cleanup } from '@testing-library/react';
import { MemoryRouter, useLocation } from 'react-router-dom';

vi.mock('../src/shared/baseurl', () => ({ BASEURL: 'http://test' }));

// The applet shows the graph; stub it and the node catalog, so no React Flow and no fetch.
vi.mock('../src/components/workflow/useNodeCatalog', () => ({
  useNodeCatalog: (selector: (state: { catalog: unknown[] }) => unknown) => selector({ catalog: [] }),
  NodeCatalogReader: () => null,
}));
vi.mock('../src/components/workflow/WorkflowGraph', () => ({
  WorkflowGraphWrapper: () => null,
}));
vi.mock('../src/io/snackbar', () => ({
  pushRunning: () => 'k',
  pushError: () => 'k',
  pushInfo: () => 'k',
  dismiss: () => {},
}));

const mockFetch = vi.fn();
global.fetch = mockFetch;

const App = (await import('../src/App')).default;
const { useProjectStore, NO_PROJECT } = await import('../src/stores/useProjectStore');
const { useProjectListStore } = await import('../src/stores/useProjectListStore');

const WORKFLOW_ID = 'wf1';
const WORKFLOW_DOC = {
  _cls: 'Simulations',
  _id: { $oid: WORKFLOW_ID },
  projectName: 'P',
  type: 'hermesWorkflow',
  resource: '',
  dataFormat: 'string',
  desc: {
    workflowName: 'Flow',
    workflow: { nodeList: ['Parameters'], nodes: { Parameters: { type: 'general.Parameters' } } },
  },
};
const APPLET_DOC = {
  _cls: 'Simulations',
  _id: { $oid: 'applet1' },
  projectName: 'P',
  type: 'hermesApplet',
  resource: '',
  dataFormat: 'string',
  desc: { datasourceName: 'My applet', workflowDocId: WORKFLOW_ID },
};
const FIRST = { name: 'First', documents: [] };
const WANTED = { name: 'P', documents: [WORKFLOW_DOC, APPLET_DOC] };
const NAMES = [{ name: 'First' }, { name: 'P' }];

const json = (data: any) => {
  return {
    ok: true,
    status: 200,
    headers: { get: () => 'application/json' },
    json: () => Promise.resolve(data),
  };
};

// As the server: /init gives the asked project, or the first one when it is unknown.
const answerAsServer = () => {
  mockFetch.mockImplementation(async (url: string) => {
    const asked = new URL(url, 'http://test').searchParams.get('project');
    if (url.includes('/init')) {
      let project: { name: string, documents: object[] } = FIRST;
      if (asked === 'P') {
        project = WANTED;
      }
      return json({ ready: true, projects: NAMES, datatypes: {}, toolkitDocs: [], project, server: {} });
    }
    if (url.includes('/project/toolkits')) {
      return json({ toolkitDocs: [] });
    }
    if (url.includes('/project/names')) {
      return json({ projects: NAMES });
    }
    if (url.includes('/llm/chats/')) {
      return json({ canSave: true, chats: [] });
    }
    if (url.includes('projectName=P')) {
      return json({ project: WANTED });
    }
    return json({ project: FIRST });
  });
};

// Shows the router's address, so a test can tell that it did not move.
const AddressProbe = () => {
  const { pathname } = useLocation();
  return <div data-testid="address">{pathname}</div>;
};

const renderApp = (path: string) => {
  return render(
    <MemoryRouter initialEntries={[path]}>
      <AddressProbe />
      <App />
    </MemoryRouter>
  );
};

beforeEach(() => {
  vi.clearAllMocks();
  answerAsServer();
  useProjectListStore.setState({ projectNames: [] });
  useProjectStore.setState({ currProjectName: NO_PROJECT, currProject: null, editedDocs: {} });
});

afterEach(() => {
  cleanup();
});

describe('the applet address', () => {
  it('shows the applet page without the header and the tree', async () => {
    renderApp(`/P/applet/${WORKFLOW_ID}`);

    expect(await screen.findByText('Flow', {}, { timeout: 5000 })).toBeTruthy();
    expect(screen.queryByText('Hera UI')).toBeNull();
    expect(screen.queryByText('Workspace Explorer')).toBeNull();
  });

  it('keeps the address as it is', async () => {
    renderApp(`/P/applet/${WORKFLOW_ID}`);

    await screen.findByText('Flow', {}, { timeout: 5000 });
    expect(screen.getByTestId('address').textContent).toBe(`/P/applet/${WORKFLOW_ID}`);
  });

  it('reaches the applet page by the applet name', async () => {
    renderApp('/P/applet/My%20applet');

    expect(await screen.findByText('My applet', {}, { timeout: 5000 })).toBeTruthy();
    expect(screen.queryByText('Hera UI')).toBeNull();
  });

  it('stays on the address and says so when the project does not exist', async () => {
    renderApp(`/NoSuchProject/applet/${WORKFLOW_ID}`);

    expect(await screen.findByText('Project not found', {}, { timeout: 5000 })).toBeTruthy();
    expect(screen.getByTestId('address').textContent).toBe(`/NoSuchProject/applet/${WORKFLOW_ID}`);
    expect(screen.queryByText('Hera UI')).toBeNull();
  });
});
