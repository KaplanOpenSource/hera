// @vitest-environment node
import { describe, it, expect } from 'vitest';
import { AppletPageStatus } from '../src/components/applet/AppletPageStatus';
import { appletWorkflowStatus } from '../src/components/applet/appletWorkflowStatus';
import { ProjectObj } from '../src/objects/ProjectObj';

const WORKFLOW_DOC: any = {
  _cls: 'Simulations',
  _id: { $oid: 'wf1' },
  projectName: 'P',
  type: 'hermesWorkflow',
  resource: '',
  dataFormat: 'string',
  desc: {
    workflowName: 'Flow',
    workflow: { nodeList: ['Parameters'], nodes: { Parameters: { type: 'general.Parameters' } } },
  },
};

const PLAIN_DOC: any = {
  _cls: 'Measurements',
  _id: { $oid: 'plain1' },
  projectName: 'P',
  type: 'ToolkitDataSource',
  resource: '/data/file.parquet',
  dataFormat: 'parquet',
  desc: { datasourceName: 'Stations' },
};

const makeProject = (name: string) => {
  return new ProjectObj({ name, documents: [WORKFLOW_DOC, PLAIN_DOC] } as any);
};

// The status of the address /P/applet/<docId>, with the given project loaded.
const statusOf = ({
  project,
  listed = [],
  docId,
  descStarted = false,
}: {
  project: ProjectObj | null,
  listed?: string[],
  docId?: string,
  descStarted?: boolean,
}) => {
  return appletWorkflowStatus({
    project,
    projectName: 'P',
    projectNames: listed.map(name => ({ name })) as any,
    savedDoc: project?.allDocuments.find(d => d.docid === docId),
    descStarted,
  });
};

describe('appletWorkflowStatus', () => {
  it('is loading while no project is loaded', () => {
    expect(statusOf({ project: null })).toBe(AppletPageStatus.Loading);
  });

  it('is no project when another project is loaded and the name is not in the list', () => {
    expect(statusOf({ project: makeProject('Other'), listed: ['Other'] })).toBe(AppletPageStatus.NoProject);
  });

  it('is loading when the project is in the list but not loaded yet', () => {
    expect(statusOf({ project: makeProject('Other'), listed: ['Other', 'P'] })).toBe(AppletPageStatus.Loading);
  });

  it('is no document when the project has no such document', () => {
    expect(statusOf({ project: makeProject('P'), docId: 'missing' })).toBe(AppletPageStatus.NoDocument);
  });

  it('is not a workflow for a plain document', () => {
    expect(statusOf({ project: makeProject('P'), docId: 'plain1' })).toBe(AppletPageStatus.NotWorkflow);
  });

  it('is loading while the typed values are not started yet', () => {
    expect(statusOf({ project: makeProject('P'), docId: 'wf1' })).toBe(AppletPageStatus.Loading);
  });

  it('is ready when the workflow is found and the typed values are started', () => {
    expect(statusOf({ project: makeProject('P'), docId: 'wf1', descStarted: true })).toBe(AppletPageStatus.Ready);
  });
});
