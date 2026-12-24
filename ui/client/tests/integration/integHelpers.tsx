import { expect } from 'vitest';
import { render, screen, fireEvent, waitFor, within, cleanup, act } from '@testing-library/react';
import { MemoryRouter } from 'react-router-dom';
import type { ProjectDocument } from '../../src/shared/types';
import App from '../../src/App';
import { NO_PROJECT, useProjectStore } from '../../src/stores/useProjectStore';
import { useProjectListStore } from '../../src/stores/useProjectListStore';

export const resetStore = () => {
  useProjectStore.setState({
    currProjectName: NO_PROJECT,
    currProject: null,
  });
  useProjectListStore.setState({ projectNames: [] });
};

/** Render the full app at a given path. */
export const renderApp = (path = '/') => {
  render(
    <MemoryRouter initialEntries={[path]}>
      <App />
    </MemoryRouter>,
  );
};

/** Open the "Actions" popover on the project tree node, which holds the document actions. */
export const openProjectActions = async () => {
  const actionsWrapper = await screen.findByLabelText('Actions', {}, { timeout: 15000 });
  await act(async () => { fireEvent.click(within(actionsWrapper).getByRole('button')); });
};

/** Open the "Project actions" popover in the header (add, load, export, delete project). */
export const openProjectMenu = async () => {
  const menuWrapper = await screen.findByLabelText('Project actions', {}, { timeout: 15000 });
  await act(async () => { fireEvent.click(within(menuWrapper).getByRole('button')); });
};

/** Click "Add project" in the header menu; the help screen has a button with the same label. */
export const clickAddProject = async () => {
  await openProjectMenu();
  const menu = await waitFor(() => {
    const popover = document.querySelector<HTMLElement>('.MuiPopover-root');
    expect(popover).not.toBeNull();
    return popover!;
  });
  const addWrapper = within(menu).getByLabelText('Add project');
  await act(async () => { fireEvent.click(within(addWrapper).getByRole('button')); });
};

/** Render the app, click "Add project", fill the dialog, submit, cleanup. */
export const createProjectViaUI = async (projectName: string) => {
  resetStore();
  renderApp('/');

  await clickAddProject();

  const dialog = await screen.findByRole('dialog');
  fireEvent.change(within(dialog).getByRole('textbox', { name: /project name/i }), {
    target: { value: projectName },
  });
  const loadRepos = within(dialog).getByRole('checkbox', { name: /load repositories/i });
  if ((loadRepos as HTMLInputElement).checked) fireEvent.click(loadRepos);

  await act(async () => {
    fireEvent.click(within(dialog).getByText('Add Project'));
  });

  await waitFor(() => {
    const names = useProjectListStore.getState().projectNames;
    expect(names.some(p => p.name === projectName)).toBe(true);
  }, { timeout: 15000 });

  cleanup();
};

/** Render the app with a project loaded, click "Add Document", fill the dialog, submit, cleanup. Returns the new doc id. */
export const addDocumentViaUI = async (
  projectName: string,
  docName: string,
  opts: { agent?: boolean } = {},
): Promise<string> => {
  resetStore();
  renderApp('/' + encodeURIComponent(projectName));

  await waitFor(() => {
    expect(useProjectStore.getState().currProject?.name).toBe(projectName);
  }, { timeout: 15000 });

  await openProjectActions();
  const addWrapper = await screen.findByLabelText('Add document');
  await act(async () => { fireEvent.click(within(addWrapper).getByRole('button')); });

  const dialog = await screen.findByRole('dialog');
  // Pick the kind first: switching kind resets the name field to a default.
  if (opts.agent) {
    fireEvent.click(within(dialog).getByRole('button', { name: 'Agent' }));
  }
  fireEvent.change(within(dialog).getByRole('textbox', { name: /^name$/i }), {
    target: { value: docName },
  });

  await act(async () => {
    fireEvent.click(within(dialog).getByRole('button', { name: /add document/i }));
  });

  await waitFor(() => {
    const docs: ProjectDocument[] = useProjectStore.getState().currProject?.documents ?? [];
    expect(docs.some(d => d.desc.datasourceName === docName)).toBe(true);
  }, { timeout: 15000 });

  const docs: ProjectDocument[] = useProjectStore.getState().currProject!.documents;
  const doc = docs.find(d => d.desc.datasourceName === docName)!;

  cleanup();
  return doc._id.$oid;
};
