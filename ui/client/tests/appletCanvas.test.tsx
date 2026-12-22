import { describe, it, expect, vi, afterEach } from 'vitest';
import { cleanup, render, screen } from '@testing-library/react';

// The editor reads the node catalog from a store and mounts a reader that fetches it; stub both.
vi.mock('../src/components/workflow/useNodeCatalog', () => ({
  useNodeCatalog: (selector: (state: { catalog: unknown[] }) => unknown) => selector({ catalog: [] }),
  NodeCatalogReader: () => null,
}));

import { AppletContent } from '../src/components/applet/AppletContent';
import { DocumentObj } from '../src/objects/DocumentObj';

const DESC: any = {
  workflowName: 'Flow',
  workflow: {
    nodeList: ['stepOne', 'stepTwo'],
    nodes: {
      stepOne: { type: 'general.RunOsCommand', Execution: { input_parameters: { Command: 'echo hi' } } },
      stepTwo: { type: 'general.RunOsCommand', requires: 'stepOne', Execution: { input_parameters: {} } },
    },
  },
};

const DOC: any = {
  _cls: 'Simulations',
  _id: { $oid: 'wf1' },
  projectName: 'P',
  type: 'hermesWorkflow',
  resource: '',
  dataFormat: 'string',
  desc: DESC,
};

const renderContent = () => {
  const savedDoc = new DocumentObj(DOC, {} as any);
  return render(
    <AppletContent projectName="P" workflowName="Flow" title="Flow" savedDoc={savedDoc} desc={DESC} setDesc={vi.fn()} />
  );
};

afterEach(() => cleanup());

describe('AppletCanvas', () => {
  it('shows the workflow nodes on the canvas', () => {
    renderContent();
    expect(screen.getAllByText('stepOne').length).toBeGreaterThan(0);
    expect(screen.getAllByText('stepTwo').length).toBeGreaterThan(0);
  });

  it('shows no add-node or templates controls', () => {
    renderContent();
    expect(screen.getByLabelText('node list')).toBeDefined();
    expect(screen.queryByLabelText('Add node')).toBeNull();
    expect(screen.queryByLabelText('Templates')).toBeNull();
  });
});
