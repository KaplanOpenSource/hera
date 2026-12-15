import { NewDocument } from '../../api/DocumentApi';
import { DocumentObj } from '../../objects/DocumentObj';
import { ProjectObj } from '../../objects/ProjectObj';
import { Collection, DocumentDesc } from '../../shared/types';

export const APPLET_DOC_TYPE = 'hermesApplet';

// The desc of an applet document: its name and the workflow it shows.
export interface AppletDesc extends DocumentDesc {
  workflowDocId?: string;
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

// The workflow of the address, and the applet document when the address is one.
export const workflowDocOfAddress = (project: ProjectObj, docId: string | undefined): AddressDocs => {
  const doc = project.allDocuments.find(d => d.docid === docId);
  if (!doc || !isAppletDoc(doc)) {
    return { workflowDoc: doc, appletDoc: undefined };
  }
  const workflowDocId = (doc.data.desc as AppletDesc).workflowDocId;
  const workflowDoc = project.allDocuments.find(d => d.docid === workflowDocId);
  return { workflowDoc, appletDoc: doc };
};
