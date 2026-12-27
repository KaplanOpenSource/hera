import { describe, it, expect, beforeEach, afterEach } from 'vitest';
import { cleanup, fireEvent, render, screen } from '@testing-library/react';
import { MemoryRouter } from 'react-router-dom';
import { AppletWorkflowButton } from '../src/components/applet/AppletWorkflowButton';
import { NO_PROJECT, useProjectStore } from '../src/stores/useProjectStore';
import { useShowDocumentStore } from '../src/stores/useShowDocumentStore';

const workflowDoc: any = {
  _cls: 'Simulations',
  _id: { $oid: 'wf1' },
  projectName: 'P',
  type: 'hermesWorkflow',
  resource: '',
  dataFormat: 'string',
  desc: { workflowName: 'Flow', workflow: { nodeList: [], nodes: {} } },
};

const renderButton = (workflowDocId: string) => {
  return render(
    <MemoryRouter>
      <AppletWorkflowButton workflowDocId={workflowDocId} />
    </MemoryRouter>
  );
};

beforeEach(() => {
  useProjectStore.setState({ currProjectName: 'P', currProject: { name: 'P', documents: [workflowDoc] } as any });
  useShowDocumentStore.setState({ request: null });
});

afterEach(() => {
  cleanup();
  useProjectStore.setState({ currProjectName: NO_PROJECT, currProject: null, editedDocs: {} });
  useShowDocumentStore.setState({ request: null });
});

describe('AppletWorkflowButton', () => {
  it('asks to show the workflow document', () => {
    renderButton('wf1');

    fireEvent.click(screen.getByRole('button', { name: 'Go to the workflow' }));

    expect(useShowDocumentStore.getState().request).toEqual({ docOid: 'wf1', seq: 1 });
  });

  it('is off when the workflow is missing', () => {
    renderButton('gone');

    const button = screen.getByRole('button', { name: 'The workflow was not found' }) as HTMLButtonElement;
    expect(button.disabled).toBe(true);
    expect(useShowDocumentStore.getState().request).toBeNull();
  });
});
