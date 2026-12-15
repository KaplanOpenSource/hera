import { describe, it, expect } from 'vitest';
import {
  APPLET_DOC_TYPE,
  appletsOfWorkflow,
  isAppletDoc,
  newAppletDocument,
  workflowDocOfAddress,
} from '../src/components/applet/appletDocs';
import { ProjectObj } from '../src/objects/ProjectObj';
import { Collection } from '../src/shared/types';

const workflowDoc = (id: string): any => {
  return {
    _cls: 'Simulations',
    _id: { $oid: id },
    projectName: 'P',
    type: 'hermesWorkflow',
    resource: '',
    dataFormat: 'string',
    desc: { workflowName: `Flow ${id}`, workflow: { nodeList: [], nodes: {} } },
  };
};

const appletDoc = (id: string, name: string, workflowDocId: string): any => {
  return {
    _cls: 'Simulations',
    _id: { $oid: id },
    projectName: 'P',
    type: APPLET_DOC_TYPE,
    resource: '',
    dataFormat: 'string',
    desc: { datasourceName: name, workflowDocId },
  };
};

const makeProject = (documents: any[]) => {
  return new ProjectObj({ name: 'P', documents } as any);
};

const namesOf = (docs: { name: string }[]) => {
  return docs.map(d => d.name);
};

describe('isAppletDoc', () => {
  it('is true only for an applet document', () => {
    const project = makeProject([workflowDoc('wf1'), appletDoc('a1', 'One', 'wf1')]);

    expect(isAppletDoc(project.allDocuments[0])).toBe(false);
    expect(isAppletDoc(project.allDocuments[1])).toBe(true);
  });
});

describe('appletsOfWorkflow', () => {
  it('gives none when the workflow has no applets', () => {
    const project = makeProject([workflowDoc('wf1')]);

    expect(appletsOfWorkflow(project, 'wf1')).toEqual([]);
  });

  it('gives the applets of the workflow, sorted by name', () => {
    const project = makeProject([
      workflowDoc('wf1'),
      appletDoc('a1', 'Zeta', 'wf1'),
      appletDoc('a2', 'Alpha', 'wf1'),
    ]);

    expect(namesOf(appletsOfWorkflow(project, 'wf1'))).toEqual(['Alpha', 'Zeta']);
  });

  it('leaves out the applets of another workflow', () => {
    const project = makeProject([
      workflowDoc('wf1'),
      workflowDoc('wf2'),
      appletDoc('a1', 'Mine', 'wf1'),
      appletDoc('a2', 'Other', 'wf2'),
    ]);

    expect(namesOf(appletsOfWorkflow(project, 'wf1'))).toEqual(['Mine']);
  });
});

describe('newAppletDocument', () => {
  it('makes a Simulations applet document that links to the workflow', () => {
    expect(newAppletDocument('P', 'My applet', 'wf1')).toEqual({
      projectName: 'P',
      collection: Collection.Simulations,
      type: 'hermesApplet',
      resource: '',
      dataFormat: 'string',
      desc: { datasourceName: 'My applet', workflowDocId: 'wf1' },
    });
  });
});

describe('workflowDocOfAddress', () => {
  const project = makeProject([
    workflowDoc('wf1'),
    appletDoc('a1', 'One', 'wf1'),
    appletDoc('a2', 'Lost', 'gone'),
  ]);

  it('gives the workflow for a workflow id', () => {
    const { workflowDoc: found, appletDoc: applet } = workflowDocOfAddress(project, 'wf1');

    expect(found?.docid).toBe('wf1');
    expect(applet).toBeUndefined();
  });

  it('gives the linked workflow and the applet for an applet id', () => {
    const { workflowDoc: found, appletDoc: applet } = workflowDocOfAddress(project, 'a1');

    expect(found?.docid).toBe('wf1');
    expect(applet?.docid).toBe('a1');
  });

  it('gives no workflow for an applet whose workflow is gone', () => {
    const { workflowDoc: found, appletDoc: applet } = workflowDocOfAddress(project, 'a2');

    expect(found).toBeUndefined();
    expect(applet?.docid).toBe('a2');
  });

  it('gives nothing for an unknown id', () => {
    expect(workflowDocOfAddress(project, 'missing')).toEqual({ workflowDoc: undefined, appletDoc: undefined });
  });
});
