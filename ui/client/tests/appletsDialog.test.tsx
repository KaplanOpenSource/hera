import { describe, it, expect, vi, beforeEach, afterEach } from 'vitest';
import { act, render, screen, cleanup, fireEvent, within } from '@testing-library/react';
import { MemoryRouter } from 'react-router-dom';
import { AppletsDialog } from '../src/components/applet/AppletsDialog';
import { NO_PROJECT, useProjectStore } from '../src/stores/useProjectStore';
import { useShowDocumentStore } from '../src/stores/useShowDocumentStore';
import { useViewSettingsStore } from '../src/stores/useViewSettingsStore';

const { create, deleteDocs } = vi.hoisted(() => {
  return { create: vi.fn(), deleteDocs: vi.fn() };
});

vi.mock('../src/api/api', () => ({
  documentApi: { create },
}));
vi.mock('../src/io/deleteDocuments', () => ({
  deleteDocuments: deleteDocs,
}));

const workflowDoc: any = {
  _cls: 'Simulations',
  _id: { $oid: 'wf1' },
  projectName: 'P',
  type: 'hermesWorkflow',
  resource: '',
  dataFormat: 'string',
  desc: { workflowName: 'Flow', workflow: { nodeList: [], nodes: {} } },
};

const appletDoc = (id: string, name: string, workflowDocId: string): any => {
  return {
    _cls: 'Simulations',
    _id: { $oid: id },
    projectName: 'P',
    type: 'hermesApplet',
    resource: '',
    dataFormat: 'string',
    desc: { datasourceName: name, workflowDocId },
  };
};

const loadProject = (documents: any[]) => {
  useProjectStore.setState({ currProjectName: 'P', currProject: { name: 'P', documents } as any });
};

const OPEN = 'Open the applet in a new tab';
const CREATE = 'Create the applet';

const renderDialog = ({
  isChanged,
  save,
  onClose,
}: {
  isChanged?: boolean,
  save?: () => Promise<void>,
  onClose?: () => void,
}) => {
  return render(
    <MemoryRouter>
      <AppletsDialog
        open={true}
        onClose={onClose ?? (() => {})}
        projectName="P"
        workflowDocId="wf1"
        workflowName="Flow"
        isChanged={isChanged}
        save={save}
      />
    </MemoryRouter>
  );
};

// The row box that holds the given name.
const rowOf = (name: string) => {
  return screen.getByText(name).parentElement as HTMLElement;
};

// Makes window.open return the given tab, and returns the spy.
const mockOpen = (tab: { location: { href: string } } | null) => {
  return vi.spyOn(window, 'open').mockImplementation(() => { return tab as unknown as Window | null; });
};

beforeEach(() => {
  useViewSettingsStore.getState().setViewSettings({ alwaysSaveBeforeRun: false });
  loadProject([workflowDoc, appletDoc('a1', 'Zeta', 'wf1'), appletDoc('a2', 'Alpha', 'wf1'), appletDoc('a3', 'Other', 'wf2')]);
  create.mockReset();
  deleteDocs.mockReset();
  useShowDocumentStore.setState({ request: null });
});

afterEach(() => {
  cleanup();
  vi.restoreAllMocks();
  useProjectStore.setState({ currProjectName: NO_PROJECT, currProject: null, editedDocs: {} });
});

describe('AppletsDialog list', () => {
  it('shows the title, the Default row and the applets of this workflow in order', () => {
    renderDialog({});

    expect(screen.getByText('Applets of Flow')).toBeTruthy();
    const names = screen.getAllByText(/^(Default|Alpha|Zeta|Other)$/).map(e => e.textContent);
    expect(names).toEqual(['Default', 'Alpha', 'Zeta']);
  });

  it('has no delete icon on the Default row', () => {
    renderDialog({});

    expect(within(rowOf('Default')).queryByRole('button', { name: 'Delete applet' })).toBeNull();
    expect(within(rowOf('Alpha')).getByRole('button', { name: 'Delete applet' })).toBeTruthy();
  });

  it('opens the right address for each row', () => {
    const open = mockOpen(null);
    renderDialog({});

    fireEvent.click(within(rowOf('Default')).getByRole('button', { name: OPEN }));
    fireEvent.click(within(rowOf('Alpha')).getByRole('button', { name: OPEN }));

    expect(open).toHaveBeenNthCalledWith(1, '/P/applet/wf1', '_blank');
    expect(open).toHaveBeenNthCalledWith(2, '/P/applet/Alpha', '_blank');
  });
});

describe('AppletsDialog show document', () => {
  it('asks to show the applet document, opens no browser tab, and closes the dialog', () => {
    loadProject([workflowDoc, appletDoc('a1', 'Alpha', 'wf1')]);
    const open = mockOpen(null);
    const onClose = vi.fn();
    renderDialog({ onClose });
    fireEvent.click(within(rowOf('Alpha')).getByRole('button', { name: 'Show the applet document' }));
    expect(useShowDocumentStore.getState().request).toEqual({ docOid: 'a1', seq: 1 });
    expect(open).not.toHaveBeenCalled();
    expect(onClose).toHaveBeenCalledTimes(1);
  });

  it('has no document button on the Default row', () => {
    loadProject([workflowDoc, appletDoc('a1', 'Alpha', 'wf1')]);
    renderDialog({});
    expect(within(rowOf('Default')).queryByRole('button', { name: 'Show the applet document' })).toBeNull();
  });
});

describe('AppletsDialog create', () => {
  it('makes the right document and sets the project from the answer', async () => {
    const answer = { name: 'P', documents: [workflowDoc, appletDoc('a4', 'New one', 'wf1')] };
    create.mockResolvedValue({ project: answer, addedDocId: 'a4' });
    renderDialog({});

    fireEvent.change(screen.getByLabelText('New applet name'), { target: { value: 'New one' } });
    await act(async () => {
      fireEvent.click(screen.getByRole('button', { name: CREATE }));
    });

    expect(create).toHaveBeenCalledTimes(1);
    expect(create.mock.calls[0][0]).toEqual({
      projectName: 'P',
      collection: 'Simulations',
      type: 'hermesApplet',
      resource: '',
      dataFormat: 'string',
      desc: { datasourceName: 'New one', workflowDocId: 'wf1' },
    });
    expect(screen.getByText('New one')).toBeTruthy();
  });

  it('turns Create off for an empty name or a name used by any applet of the project', () => {
    renderDialog({});
    const createButton = screen.getByRole('button', { name: CREATE }) as HTMLButtonElement;
    const field = screen.getByLabelText('New applet name');

    expect(createButton.disabled).toBe(true);
    fireEvent.change(field, { target: { value: 'Alpha' } });
    expect(createButton.disabled).toBe(true);
    fireEvent.change(field, { target: { value: 'Other' } });
    expect(createButton.disabled).toBe(true);
    fireEvent.change(field, { target: { value: 'Fresh' } });
    expect(createButton.disabled).toBe(false);
  });
});

describe('AppletsDialog save and delete', () => {
  it('shows the checkbox only when save is given', () => {
    renderDialog({});

    expect(screen.queryByLabelText('Save the workflow before opening')).toBeNull();
  });

  it('saves first, then points the new tab at the applet, when the checkbox is on', async () => {
    const tab = { location: { href: '' } };
    const open = mockOpen(tab);
    let hrefAtSave = 'not saved';
    const save = vi.fn(async () => { hrefAtSave = tab.location.href; });
    renderDialog({ isChanged: true, save });

    fireEvent.click(screen.getByLabelText('Save the workflow before opening'));
    expect(useViewSettingsStore.getState().viewSettings.alwaysSaveBeforeRun).toBe(true);
    await act(async () => {
      fireEvent.click(within(rowOf('Alpha')).getByRole('button', { name: OPEN }));
    });

    expect(save).toHaveBeenCalledTimes(1);
    expect(open).toHaveBeenCalledWith('', '_blank');
    expect(hrefAtSave).toBe('');
    expect(tab.location.href).toBe('/P/applet/Alpha');
  });

  it('does not save when the checkbox is off', () => {
    const open = mockOpen(null);
    const save = vi.fn(async () => {});
    renderDialog({ isChanged: true, save });

    fireEvent.click(within(rowOf('Default')).getByRole('button', { name: OPEN }));

    expect(save).not.toHaveBeenCalled();
    expect(open).toHaveBeenCalledWith('/P/applet/wf1', '_blank');
  });

  it('asks before it deletes an applet', async () => {
    renderDialog({});

    fireEvent.click(within(rowOf('Zeta')).getByRole('button', { name: 'Delete applet' }));
    expect(screen.getByText('Are you sure you want to delete Zeta?')).toBeTruthy();
    expect(deleteDocs).not.toHaveBeenCalled();
    await act(async () => {
      fireEvent.click(screen.getByRole('button', { name: 'Yes' }));
    });

    expect(deleteDocs).toHaveBeenCalledWith(['a1']);
  });
});
