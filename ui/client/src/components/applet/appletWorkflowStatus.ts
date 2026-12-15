import { DocumentObj } from '../../objects/DocumentObj';
import { ProjectObj } from '../../objects/ProjectObj';
import { ProjectName, WorkflowDesc } from '../../shared/types';
import { getWorkflowBlock, isWorkflowDoc } from '../../shared/workflow';
import { AppletPageStatus } from './AppletPageStatus';

// True when the saved document holds a workflow that can be shown.
export const isShowableWorkflow = (savedDoc: DocumentObj) => {
  return isWorkflowDoc(savedDoc.data) && getWorkflowBlock((savedDoc.data.desc as WorkflowDesc).workflow) !== undefined;
};

// What the applet page can show for the project and document of the address.
export const appletWorkflowStatus = ({
  project,
  projectName,
  projectNames,
  savedDoc,
  descStarted,
}: {
  project: ProjectObj | null,
  projectName: string | undefined,
  projectNames: ProjectName[],
  savedDoc: DocumentObj | undefined,
  descStarted: boolean,
}) => {
  if (!project) {
    return AppletPageStatus.Loading;
  }
  if (project.name !== projectName) {
    // A project in the list is still on its way; any other name does not exist.
    if (projectNames.some(p => p.name === projectName)) {
      return AppletPageStatus.Loading;
    }
    return AppletPageStatus.NoProject;
  }
  if (!savedDoc) {
    return AppletPageStatus.NoDocument;
  }
  if (!isShowableWorkflow(savedDoc)) {
    return AppletPageStatus.NotWorkflow;
  }
  if (!descStarted) {
    return AppletPageStatus.Loading;
  }
  return AppletPageStatus.Ready;
};
