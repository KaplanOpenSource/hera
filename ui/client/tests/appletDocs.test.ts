// @vitest-environment node
import { describe, it, expect } from 'vitest';
import {
  APPLET_DOC_TYPE,
  appletAddressKey,
  appletNameUsed,
  appletsOfWorkflow,
  deletedAppletsMessage,
  isAppletDoc,
  newAppletDocument,
  withLinkedApplets,
  workflowDocOfAddress,
} from '../src/components/applet/appletDocs';
import { ProjectObj } from '../src/objects/ProjectObj';
import { Collection } from '../src/shared/types';
import { NO_PROJECT, useProjectStore } from '../src/stores/useProjectStore';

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

  it('gives the linked workflow and the applet for an applet name', () => {
    const { workflowDoc: found, appletDoc: applet } = workflowDocOfAddress(project, 'One');

    expect(found?.docid).toBe('wf1');
    expect(applet?.docid).toBe('a1');
  });

  it('takes the id before a name', () => {
    const named = makeProject([workflowDoc('wf1'), appletDoc('a1', 'a2', 'wf1'), appletDoc('a2', 'Two', 'wf1')]);

    expect(workflowDocOfAddress(named, 'a2').appletDoc?.docid).toBe('a2');
  });

  it('gives nothing for an unknown name', () => {
    expect(workflowDocOfAddress(project, 'No such applet')).toEqual({ workflowDoc: undefined, appletDoc: undefined });
  });
});

describe('appletNameUsed', () => {
  it('is true only for the name of an applet document of the project', () => {
    const project = makeProject([workflowDoc('wf1'), workflowDoc('wf2'), appletDoc('a1', 'One', 'wf2')]);

    expect(appletNameUsed(project, 'One')).toBe(true);
    expect(appletNameUsed(project, 'Two')).toBe(false);
    expect(appletNameUsed(project, 'Flow wf1')).toBe(false);
  });
});

describe('appletAddressKey', () => {
  it('gives the name of an applet document and the id of any other document', () => {
    const project = makeProject([workflowDoc('wf1'), appletDoc('a1', 'One', 'wf1')]);

    expect(appletAddressKey(project.allDocuments[0])).toBe('wf1');
    expect(appletAddressKey(project.allDocuments[1])).toBe('One');
  });
});

describe('withLinkedApplets', () => {
  it('adds the applets of a workflow in the list, once', () => {
    const project = makeProject([workflowDoc('wf1'), appletDoc('a1', 'A', 'wf1'), appletDoc('a2', 'B', 'wf1'), appletDoc('a3', 'C', 'wf2')]);

    expect(withLinkedApplets(project, ['wf1', 'a2'])).toEqual(['wf1', 'a2', 'a1']);
  });

  it('keeps the list as it is when no workflow has applets, or there is no project', () => {
    const project = makeProject([workflowDoc('wf1'), appletDoc('a3', 'C', 'wf2')]);

    expect(withLinkedApplets(project, ['wf1'])).toEqual(['wf1']);
    expect(withLinkedApplets(null, ['wf1'])).toEqual(['wf1']);
  });
});

describe('deletedAppletsMessage', () => {
  it('names the applets that go with a workflow, and says nothing when there are none', () => {
    const documents = [workflowDoc('wf1'), workflowDoc('wf2'), appletDoc('a1', 'Alpha', 'wf1'), appletDoc('a2', 'Beta', 'wf1')];
    useProjectStore.setState({ currProjectName: 'P', currProject: { name: 'P', documents } as any });

    expect(deletedAppletsMessage(['wf1'])).toBe('These applets will be deleted too: Alpha, Beta.');
    expect(deletedAppletsMessage(['wf1', 'a1'])).toBe('These applets will be deleted too: Beta.');
    expect(deletedAppletsMessage(['wf2'])).toBeUndefined();

    useProjectStore.setState({ currProjectName: NO_PROJECT, currProject: null, editedDocs: {} });
  });
});
