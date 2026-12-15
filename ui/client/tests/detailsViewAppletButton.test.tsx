import { describe, it, expect, beforeEach, afterEach } from 'vitest';
import { render, screen, cleanup } from '@testing-library/react';
import { MemoryRouter } from 'react-router-dom';
import { DetailsViewDocumentContent } from '../src/components/details/DetailsViewDocumentContent';
import { DocumentObj, ProjectObj } from '../src/objects/ProjectObj';
import { WORKFLOW_DOC_TYPE } from '../src/shared/workflow';
import { NO_PROJECT, useProjectStore } from '../src/stores/useProjectStore';

const TOOLTIP = 'Applets of this workflow';

const makeDoc = (type: string, desc: { [key: string]: unknown }) => {
  const data = { _id: { $oid: '1' }, _cls: 'C', type, desc, resource: '/r' } as any;
  const project = new ProjectObj({ name: 'P', documents: [data] } as any);
  return new DocumentObj(data, project);
};

beforeEach(() => {
  useProjectStore.setState({ editedDocs: {} });
});

afterEach(() => {
  cleanup();
  useProjectStore.setState({ currProjectName: NO_PROJECT, currProject: null });
});

describe('Open as applet button in the document title row', () => {
  it('shows for a workflow document', () => {
    const workflow = { nodeList: ['A'], nodes: { A: { type: 'general.RunOsCommand' } } };
    render(<DetailsViewDocumentContent doc={makeDoc(WORKFLOW_DOC_TYPE, { workflow })} />);

    expect(screen.getAllByRole('button', { name: TOOLTIP })).toHaveLength(1);
  });

  it('does not show for a document that is not a workflow', () => {
    render(<DetailsViewDocumentContent doc={makeDoc('sometype', { myField: 'hello' })} />);

    expect(screen.queryByRole('button', { name: TOOLTIP })).toBeNull();
  });
});

describe('Go to the workflow button in the document title row', () => {
  const GO_TOOLTIP = 'Go to the workflow';

  it('shows for an applet document', () => {
    const workflowData = { _id: { $oid: 'wf1' }, _cls: 'C', type: WORKFLOW_DOC_TYPE, desc: {}, resource: '' };
    useProjectStore.setState({ currProjectName: 'P', currProject: { name: 'P', documents: [workflowData] } as any });
    render(
      <MemoryRouter>
        <DetailsViewDocumentContent doc={makeDoc('hermesApplet', { datasourceName: 'App', workflowDocId: 'wf1' })} />
      </MemoryRouter>
    );

    expect(screen.getAllByRole('button', { name: GO_TOOLTIP })).toHaveLength(1);
    expect(screen.getAllByRole('button', { name: 'Open the applet in a new tab' })).toHaveLength(1);
  });

  it('does not show for a workflow document', () => {
    const workflow = { nodeList: ['A'], nodes: { A: { type: 'general.RunOsCommand' } } };
    render(<DetailsViewDocumentContent doc={makeDoc(WORKFLOW_DOC_TYPE, { workflow })} />);

    expect(screen.queryByRole('button', { name: GO_TOOLTIP })).toBeNull();
    expect(screen.queryByRole('button', { name: 'Open the applet in a new tab' })).toBeNull();
  });
});
