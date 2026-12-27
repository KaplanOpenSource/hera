import { describe, it, expect, beforeEach, afterEach } from 'vitest';
import { render, screen, cleanup, fireEvent } from '@testing-library/react';
import { MemoryRouter } from 'react-router-dom';
import { OpenAppletButton } from '../src/components/applet/OpenAppletButton';
import { NO_PROJECT, useProjectStore } from '../src/stores/useProjectStore';

const TOOLTIP = 'Applets of this workflow';

const WORKFLOW_DOC: any = {
  _cls: 'Simulations',
  _id: { $oid: 'doc1' },
  projectName: 'my project',
  type: 'hermesWorkflow',
  resource: '',
  dataFormat: 'string',
  desc: { workflowName: 'Flow', workflow: { nodeList: [], nodes: {} } },
};

const appletDoc = (oid: string, name: string, workflowDocId: string): any => {
  return {
    _cls: 'Simulations',
    _id: { $oid: oid },
    projectName: 'my project',
    type: 'hermesApplet',
    resource: '',
    dataFormat: 'string',
    desc: { datasourceName: name, workflowDocId },
  };
};

const renderButton = () => {
  return render(
    <MemoryRouter>
      <OpenAppletButton projectName="my project" docId="doc1" />
    </MemoryRouter>
  );
};

beforeEach(() => {
  useProjectStore.setState({
    currProjectName: 'my project',
    currProject: { name: 'my project', documents: [WORKFLOW_DOC] } as any,
    editedDocs: {},
  });
});

afterEach(() => {
  cleanup();
  useProjectStore.setState({ currProjectName: NO_PROJECT, currProject: null, editedDocs: {} });
});

describe('OpenAppletButton', () => {
  it('has the tooltip text and is not disabled', () => {
    renderButton();

    const button = screen.getByRole('button', { name: TOOLTIP }) as HTMLButtonElement;
    expect(button.disabled).toBe(false);
  });

  it('opens the applets dialog with the workflow name on click', () => {
    renderButton();
    expect(screen.queryByText('Applets of Flow')).toBeNull();

    fireEvent.click(screen.getByRole('button', { name: TOOLTIP }));

    expect(screen.getByText('Applets of Flow')).toBeTruthy();
    expect(screen.getByText('Default')).toBeTruthy();
  });

  it('has no right-click menu', () => {
    renderButton();

    fireEvent.contextMenu(screen.getByRole('button', { name: TOOLTIP }));

    expect(screen.queryByRole('menu')).toBeNull();
    expect(screen.queryByText('Open applet')).toBeNull();
  });

  it('shows no badge when the workflow has no applets', () => {
    renderButton();

    const button = screen.getByRole('button', { name: TOOLTIP });
    expect(button.querySelector('.MuiBadge-invisible')).toBeTruthy();
    expect(button.textContent).toBe('');
  });

  it('shows the number of applets of the workflow on the badge', () => {
    useProjectStore.setState({
      currProject: {
        name: 'my project',
        documents: [WORKFLOW_DOC, appletDoc('a1', 'A', 'doc1'), appletDoc('a2', 'B', 'doc1'), appletDoc('a3', 'C', 'other')],
      } as any,
    });
    renderButton();

    const button = screen.getByRole('button', { name: TOOLTIP });
    expect(button.querySelector('.MuiBadge-invisible')).toBeNull();
    expect(button.textContent).toBe('2');
  });
});
