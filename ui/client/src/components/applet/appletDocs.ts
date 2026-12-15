import { NewDocument } from '../../api/DocumentApi';
import { DocumentObj } from '../../objects/DocumentObj';
import { ProjectObj } from '../../objects/ProjectObj';
import { Collection, DocumentDesc } from '../../shared/types';
import { useProjectStore } from '../../stores/useProjectStore';
import { AppletLayout } from './layout/AppletLayout';

export const APPLET_DOC_TYPE = 'hermesApplet';

// The desc of an applet document: its name, the workflow it shows and how its page is arranged.
export interface AppletDesc extends DocumentDesc {
  workflowDocId?: string;
  layout?: AppletLayout;
}

// The documents an applet address points at.
export interface AddressDocs {
  workflowDoc: DocumentObj | undefined,
  appletDoc: DocumentObj | undefined,
}

// True when the document is an applet document.
export const isAppletDoc = (doc: DocumentObj) => {
  return doc.data.type === APPLET_DOC_TYPE;
};

// The applet documents that link to the workflow, sorted by name.
export const appletsOfWorkflow = (project: ProjectObj, workflowDocId: string) => {
  const applets = project.allDocuments.filter(d => {
    return isAppletDoc(d) && (d.data.desc as AppletDesc).workflowDocId === workflowDocId;
  });
  applets.sort((a, b) => {
    return a.name.localeCompare(b.name);
  });
  return applets;
};

// The document to send to create for a new applet of the workflow.
export const newAppletDocument = (projectName: string, appletName: string, workflowDocId: string): NewDocument => {
  const desc: AppletDesc = { datasourceName: appletName, workflowDocId };
  return {
    projectName,
    collection: Collection.Simulations,
    type: APPLET_DOC_TYPE,
    resource: '',
    dataFormat: 'string',
    desc,
  };
};

// True when an applet document of the project has this name.
export const appletNameUsed = (project: ProjectObj, name: string) => {
  return project.allDocuments.some(d => isAppletDoc(d) && d.name === name);
};

// The address key of a document: the name for an applet document, else the id.
export const appletAddressKey = (doc: DocumentObj) => {
  if (isAppletDoc(doc)) {
    return doc.name;
  }
  return doc.docid;
};

// The workflow of the address, and the applet document when the address is one.
export const workflowDocOfAddress = (project: ProjectObj, appletKey: string | undefined): AddressDocs => {
  // An id wins over a name, so old id links keep working.
  let doc = project.allDocuments.find(d => d.docid === appletKey);
  if (!doc) {
    doc = project.allDocuments.find(d => isAppletDoc(d) && d.name === appletKey);
  }
  if (!doc || !isAppletDoc(doc)) {
    return { workflowDoc: doc, appletDoc: undefined };
  }
  const workflowDocId = (doc.data.desc as AppletDesc).workflowDocId;
  const workflowDoc = project.allDocuments.find(d => d.docid === workflowDocId);
  return { workflowDoc, appletDoc: doc };
};

// The applets that link to a workflow among the ids and are not among them.
export const linkedApplets = (project: ProjectObj | null, docOids: string[]) => {
  if (!project) {
    return [];
  }
  return project.allDocuments.filter(doc => {
    const workflowDocId = (doc.data.desc as AppletDesc).workflowDocId;
    return isAppletDoc(doc) && workflowDocId !== undefined && docOids.includes(workflowDocId) && !docOids.includes(doc.docid);
  });
};

// The given ids, plus the applets that link to a workflow among them.
export const withLinkedApplets = (project: ProjectObj | null, docOids: string[]) => {
  return [...docOids, ...linkedApplets(project, docOids).map(d => d.docid)];
};

// The line a delete question adds when applets go with the documents.
export const deletedAppletsMessage = (docOids: string[]) => {
  const applets = linkedApplets(useProjectStore.getState().getProject(), docOids);
  if (applets.length === 0) {
    return undefined;
  }
  return `These applets will be deleted too: ${applets.map(d => d.name).join(', ')}.`;
};
