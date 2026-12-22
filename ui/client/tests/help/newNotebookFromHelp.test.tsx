import { act, cleanup, fireEvent, render, screen, within } from '@testing-library/react';
import { MemoryRouter, useLocation } from 'react-router-dom';
import { afterEach, beforeAll, beforeEach, expect, it, vi } from 'vitest';
import { ProjectLayout } from '../../src/components/layout/ProjectLayout';
import { useProjectStore } from '../../src/stores/useProjectStore';
import { fakeLayoutSize } from '../helpers/chatLayout';
import { mockApiCall } from '../helpers/mockApiCall';

vi.mock('../../src/components/layout/LayoutPanel', () => ({
  LayoutPanel: () => null,
}));
vi.mock('../../src/io/savedChats', () => ({
  refreshSavedChats: () => {},
  saveEndedChats: () => {},
  stopRunningChats: () => {},
  stopAndDropChat: () => {},
}));

const notebook = {
  _id: { $oid: 'nb1' },
  desc: { datasourceName: 'Notebook1' },
  type: 'notebook',
  _cls: 'Metadata.Cache',
  resource: '/tmp/Notebook1.ipynb',
  dataFormat: 'JSON_dict',
  projectName: 'P',
};

const Page = () => {
  const project = useProjectStore().getProject();
  const { pathname } = useLocation();
  return (
    <>
      <div data-testid="path">{pathname}</div>
      <ProjectLayout project={project!} treeCollapsed={false} resetSignal={0} chatSignal={0} />
    </>
  );
};

beforeAll(() => {
  fakeLayoutSize();
});

beforeEach(() => {
  useProjectStore.setState({ currProjectName: 'P', currProject: { name: 'P', documents: [] }, editedDocs: {} });
});

afterEach(() => {
  cleanup();
});

it('opens a new notebook in its tab and puts it in the URL', async () => {
  mockApiCall().postJson.mockResolvedValueOnce({
    document: notebook,
    project: { name: 'P', documents: [notebook] },
    addedDocId: 'nb1',
  });
  render(<MemoryRouter initialEntries={['/P']}><Page /></MemoryRouter>);
  await act(async () => {
    fireEvent.click(screen.getByRole('button', { name: /new notebook/i }));
  });
  const dialog = await screen.findByRole('dialog');
  await act(async () => {
    fireEvent.click(within(dialog).getByRole('button', { name: /add document/i }));
  });

  expect(screen.getByTestId('path').textContent).toBe('/P/nb1');
  const tab = document.querySelector('.flexlayout__tab_button:not([class*="stamp"])');
  expect(tab?.textContent).toContain('Notebook1');
});
