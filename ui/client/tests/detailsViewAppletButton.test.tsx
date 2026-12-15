import { describe, it, expect, beforeEach, afterEach } from 'vitest';
import { render, screen, cleanup } from '@testing-library/react';
import { DetailsViewDocumentContent } from '../src/components/details/DetailsViewDocumentContent';
import { DocumentObj, ProjectObj } from '../src/objects/ProjectObj';
import { WORKFLOW_DOC_TYPE } from '../src/shared/workflow';
import { useProjectStore } from '../src/stores/useProjectStore';

const TOOLTIP = 'Open as applet in a new tab (shows the saved workflow, right click for options)';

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
