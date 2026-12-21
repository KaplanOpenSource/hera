import { AccountTree } from '@mui/icons-material';
import { useMemo } from 'react';
import { ButtonTooltip } from '../../elements/ButtonTooltip';
import { ProjectObj } from '../../objects/ProjectObj';
import { useShowDocument } from '../../shared/useShowDocument';
import { useProjectStore } from '../../stores/useProjectStore';

// Shows the workflow document that an applet document links to.
export const AppletWorkflowButton = ({
  workflowDocId,
}: {
  workflowDocId?: string,
}) => {
  const currProject = useProjectStore(state => state.currProject);
  const showDocument = useShowDocument();

  const found = useMemo(() => {
    if (!currProject || !workflowDocId) {
      return false;
    }
    return new ProjectObj(currProject).documentIds.has(workflowDocId);
  }, [currProject, workflowDocId]);

  let title = 'Go to the workflow';
  if (!found) {
    title = 'The workflow was not found';
  }

  const goToWorkflow = () => {
    if (workflowDocId) {
      showDocument(workflowDocId);
    }
  };

  return (
    <ButtonTooltip title={title} aria-label={title} onClick={goToWorkflow} disabled={!found}>
      <AccountTree />
    </ButtonTooltip>
  );
};
