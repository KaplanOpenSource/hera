import { OpenInNew } from '@mui/icons-material';
import { SxProps, Theme } from '@mui/material';
import { useMemo, useState } from 'react';
import { ButtonTooltip } from '../../elements/ButtonTooltip';
import { WorkflowDesc } from '../../shared/types';
import { useProjectStore } from '../../stores/useProjectStore';
import { AppletsDialog } from './AppletsDialog';

const TITLE = 'Applets of this workflow';

// Opens the dialog that lists, opens and makes the applets of a workflow document.
export const OpenAppletButton = ({
  projectName,
  docId,
  isChanged,
  save,
  sx,
}: {
  projectName: string,
  docId: string,
  // True when the open document has unsaved edits.
  isChanged?: boolean,
  // Persists the current document; awaited before opening when saving is requested.
  save?: () => Promise<void>,
  sx?: SxProps<Theme>,
}) => {
  const [open, setOpen] = useState(false);
  const currProject = useProjectStore(state => state.currProject);
  const getProject = useProjectStore(state => state.getProject);

  // getProject builds a new object on every call, so keep one per loaded project.
  const workflowName = useMemo(() => {
    const doc = getProject()?.allDocuments.find(d => d.docid === docId);
    if (!doc) {
      return '';
    }
    return (doc.data.desc as WorkflowDesc).workflowName ?? doc.name;
  }, [currProject, getProject, docId]);

  return (
    <>
      <ButtonTooltip
        title={TITLE}
        aria-label={TITLE}
        onClick={() => setOpen(true)}
        sx={sx}
      >
        <OpenInNew />
      </ButtonTooltip>
      <AppletsDialog
        open={open}
        onClose={() => setOpen(false)}
        projectName={projectName}
        workflowDocId={docId}
        workflowName={workflowName}
        isChanged={isChanged}
        save={save}
      />
    </>
  );
};
