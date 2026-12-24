import { describe, it, expect, vi, afterEach } from 'vitest';
import { render, screen, cleanup, fireEvent, within, act } from '@testing-library/react';
import { MemoryRouter, Route, Routes } from 'react-router-dom';
import { ProjectTreeView } from '../src/components/project/ProjectTreeView';
import { ProjectObj } from '../src/objects/ProjectObj';
import { ProjectEntire } from '../src/shared/types';
import { PROJECT_FILES_ID } from '../src/shared/idDocId';

vi.mock('../src/io/FetchProjects', () => ({
  fetchProjectDetails: vi.fn(),
}));
vi.mock('../src/io/snackbar', () => ({
  pushRunning: () => 'mock-key',
  pushError: () => 'mock-key',
  dismiss: () => {},
}));
vi.mock('../src/components/project/AddDocumentButton', () => ({
  AddDocumentButton: () => null,
}));
vi.mock('../src/components/project/ProjectViewSettingsButton', () => ({
  ProjectViewSettingsButton: () => null,
}));
vi.mock('../src/components/project/RepoTreeWhole', () => ({
  RepoTreeWhole: () => null,
}));

const makeProject = (documents: ProjectEntire['documents'] = []): ProjectObj => {
  return new ProjectObj({
    name: 'TestProject',
    documents: [
      {
        _cls: 'Config',
        _id: { $oid: 'config-id' },
        projectName: 'TestProject',
        desc: { filesDirectory: '/tmp/test' },
        type: 'TestProject__config__',
        resource: '',
        dataFormat: 'json',
      },
      ...documents,
    ],
  });
};

const renderTree = (project: ProjectObj, onSelectItem = vi.fn()) => {
  return render(
    <MemoryRouter>
      <ProjectTreeView
        project={project}
        onSelectItem={onSelectItem}
      />
    </MemoryRouter>
  );
};

describe('ProjectTreeView', () => {
  afterEach(() => {
    cleanup();
  });

  it('has no project row and no files directory row', () => {
    renderTree(makeProject());
    expect(screen.queryByText('Project TestProject')).toBeNull();
    expect(screen.queryByText('/tmp/test')).toBeNull();
    expect(screen.getByText('Workspace Explorer')).toBeDefined();
  });

  it('renders document names when documents exist', () => {
    const project = makeProject([
      {
        _cls: 'Document',
        _id: { $oid: 'doc-1' },
        projectName: 'TestProject',
        desc: { datasourceName: 'MyDataSource', toolkit: 'toolkitA' },
        type: 'typeA',
        resource: 'some resource',
        dataFormat: 'json',
      },
    ]);
    renderTree(project);
    expect(screen.getByText('MyDataSource')).toBeDefined();
  });

  it('groups documents by toolkit when multiple toolkits exist', () => {
    const project = makeProject([
      {
        _cls: 'Document',
        _id: { $oid: 'doc-1' },
        projectName: 'TestProject',
        desc: { datasourceName: 'Doc1', toolkit: 'toolkitA' },
        type: 'typeA',
        resource: '',
        dataFormat: 'json',
      },
      {
        _cls: 'Document',
        _id: { $oid: 'doc-2' },
        projectName: 'TestProject',
        desc: { datasourceName: 'Doc2', toolkit: 'toolkitA' },
        type: 'typeA',
        resource: '',
        dataFormat: 'json',
      },
      {
        _cls: 'Document',
        _id: { $oid: 'doc-3' },
        projectName: 'TestProject',
        desc: { datasourceName: 'Doc3', toolkit: 'toolkitB' },
        type: 'typeA',
        resource: '',
        dataFormat: 'json',
      },
      {
        _cls: 'Document',
        _id: { $oid: 'doc-4' },
        projectName: 'TestProject',
        desc: { datasourceName: 'Doc4', toolkit: 'toolkitB' },
        type: 'typeA',
        resource: '',
        dataFormat: 'json',
      },
    ]);
    renderTree(project);
    expect(screen.getByText('toolkitA')).toBeDefined();
    expect(screen.getByText('toolkitB')).toBeDefined();
  });

  it('renders documents flat when no differentiating desc fields exist', () => {
    const project = makeProject([
      {
        _cls: 'Document',
        _id: { $oid: 'doc-1' },
        projectName: 'TestProject',
        desc: { datasourceName: 'Doc1' },
        type: 'typeA',
        resource: '',
        dataFormat: 'json',
      },
      {
        _cls: 'Document',
        _id: { $oid: 'doc-2' },
        projectName: 'TestProject',
        desc: { datasourceName: 'Doc2' },
        type: 'typeA',
        resource: '',
        dataFormat: 'json',
      },
    ]);
    renderTree(project);
    expect(screen.getByText('Doc1')).toBeDefined();
    expect(screen.getByText('Doc2')).toBeDefined();
  });

  const openActions = () => {
    fireEvent.click(within(screen.getByLabelText('Actions')).getByRole('button'));
  };

  const menuButton = (label: string) => {
    return within(screen.getByLabelText(label)).getByRole('button') as HTMLButtonElement;
  };

  it('opens the files view from the actions menu', () => {
    const onSelectItem = vi.fn();
    renderTree(makeProject(), onSelectItem);
    onSelectItem.mockClear();

    openActions();
    fireEvent.click(menuButton('Browse project files'));

    expect(onSelectItem).toHaveBeenCalledWith(PROJECT_FILES_ID);
  });

  it('opens the project config from the actions menu', () => {
    const onSelectItem = vi.fn();
    renderTree(makeProject(), onSelectItem);
    onSelectItem.mockClear();

    openActions();
    fireEvent.click(menuButton('Project config'));

    expect(onSelectItem).toHaveBeenCalledWith('config');
  });

  it('disables browsing when the project has no directory', () => {
    const project = new ProjectObj({
      name: 'TestProject',
      documents: [{
        _cls: 'Config',
        _id: { $oid: 'config-id' },
        projectName: 'TestProject',
        desc: {},
        type: 'TestProject__config__',
        resource: '',
        dataFormat: 'json',
      }],
    });
    renderTree(project);

    openActions();

    expect(menuButton('Browse project files').disabled).toBe(true);
  });

  const renderWithOpenDocument = (onSelectItem = vi.fn()) => {
    const project = makeProject([{
      _cls: 'Document',
      _id: { $oid: 'doc-1' },
      projectName: 'TestProject',
      desc: { datasourceName: 'Doc1' },
      type: 'typeA',
      resource: '',
      dataFormat: 'json',
    }]);
    const view = <ProjectTreeView project={project} onSelectItem={onSelectItem} />;
    render(
      <MemoryRouter initialEntries={['/TestProject/doc-1']}>
        <Routes>
          <Route path="/:projectName/:docId" element={view} />
          <Route path="/:projectName" element={view} />
        </Routes>
      </MemoryRouter>
    );
    return onSelectItem;
  };

  const isDocumentSelected = () => {
    return screen.getByText('Doc1').closest('[role="treeitem"]')!.getAttribute('aria-selected') === 'true';
  };

  it('opens the config from the title text and keeps the selection', () => {
    const onSelectItem = renderWithOpenDocument();
    expect(isDocumentSelected()).toBe(true);

    fireEvent.click(screen.getByText('Workspace Explorer'));

    expect(onSelectItem).toHaveBeenLastCalledWith('config');
    expect(isDocumentSelected()).toBe(true);
  });

  it('keeps the selection when the copy icon is clicked', async () => {
    const writeText = vi.fn().mockResolvedValue(undefined);
    Object.defineProperty(navigator, 'clipboard', { value: { writeText }, configurable: true });
    renderWithOpenDocument();

    await act(async () => { fireEvent.click(screen.getByLabelText('Copy project folder path')); });

    expect(writeText).toHaveBeenCalledWith('/tmp/test');
    expect(isDocumentSelected()).toBe(true);
    Object.defineProperty(navigator, 'clipboard', { value: undefined, configurable: true });
  });
});
