import { vi } from 'vitest';
import { render, screen, within } from '@testing-library/react';
import { useState } from 'react';
import { AppletDesc } from '../../src/components/applet/appletDocs';
import { AppletLayout } from '../../src/components/applet/layout/AppletLayout';
import { AppletLayoutEditor } from '../../src/components/applet/layout/AppletLayoutEditor';
import { NO_PROJECT, useProjectStore } from '../../src/stores/useProjectStore';

export const WORKFLOW_ID = 'wf1';
export const PARAM_ID = 'param:Parameters:OFversion';

const WORKFLOW_DATA: any = {
  _cls: 'Simulations',
  _id: { $oid: WORKFLOW_ID },
  projectName: 'P',
  type: 'hermesWorkflow',
  resource: '',
  dataFormat: 'string',
  desc: {
    workflowName: 'Flow',
    workflow: {
      nodeList: ['Parameters'],
      nodes: { Parameters: { type: 'general.Parameters', Execution: { input_parameters: { OFversion: 'of10' } } } },
    },
  },
};

// Holds the desc like the document view does, and reports every write.
const Harness = ({
  start,
  onWrite,
}: {
  start: AppletDesc,
  onWrite: (desc: AppletDesc) => void,
}) => {
  const [desc, setDesc] = useState(start);
  const write = (next: AppletDesc) => {
    onWrite(next);
    setDesc(next);
  };
  return <AppletLayoutEditor appletDesc={desc} setAppletDesc={write} />;
};

export const renderEditor = (layout?: AppletLayout, workflowDocId = WORKFLOW_ID) => {
  const onWrite = vi.fn();
  render(<Harness start={{ datasourceName: 'My applet', workflowDocId, layout }} onWrite={onWrite} />);
  return onWrite;
};

export const lastLayout = (onWrite: ReturnType<typeof vi.fn>) => {
  const calls = onWrite.mock.calls;
  return (calls[calls.length - 1][0] as AppletDesc).layout!;
};

export const box = (id: string) => {
  return within(screen.getByTestId(`applet-item-${id}`));
};

export const openProject = () => {
  useProjectStore.setState({ currProjectName: 'P', currProject: { name: 'P', documents: [WORKFLOW_DATA] } as any, editedDocs: {} });
};

export const closeProject = () => {
  useProjectStore.setState({ currProjectName: NO_PROJECT, currProject: null });
};
