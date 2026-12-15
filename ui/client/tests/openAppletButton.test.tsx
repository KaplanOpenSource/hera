import { describe, it, expect, beforeEach, afterEach } from 'vitest';
import { render, screen, cleanup, fireEvent } from '@testing-library/react';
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

const renderButton = () => {
  return render(<OpenAppletButton projectName="my project" docId="doc1" />);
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
});
