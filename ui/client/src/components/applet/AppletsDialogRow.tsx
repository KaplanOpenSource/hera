import { Delete } from '@mui/icons-material';
import { Box, Button, Typography } from '@mui/material';
import { ButtonTooltip } from '../../elements/ButtonTooltip';
import { useConfirm } from '../../elements/useConfirm';
import { deleteDocuments } from '../../io/deleteDocuments';
import { appletPath } from '../../shared/projectPath';

// One applet in the applets dialog: its name, an Open button and, for an applet document, a delete icon.
export const AppletsDialogRow = ({
  projectName,
  docId,
  name,
  canDelete,
  saveFirst,
  save,
}: {
  projectName: string,
  // The workflow id for the default applet, else the applet document id.
  docId: string,
  name: string,
  canDelete: boolean,
  // True when the workflow must be saved before the applet opens.
  saveFirst: boolean,
  save?: () => Promise<void>,
}) => {
  const { confirmOpen, ConfirmDialog } = useConfirm();

  const doOpen = async () => {
    const address = appletPath(projectName, docId);
    if (!saveFirst || !save) {
      window.open(address, '_blank');
      return;
    }
    // Open the tab inside the click; browsers may block it after the save.
    const tab = window.open('', '_blank');
    await save();
    if (tab) {
      tab.location.href = address;
    } else {
      window.open(address, '_blank');
    }
  };

  const doDelete = async () => {
    if ((await confirmOpen({ title: `Are you sure you want to delete ${name}?` })).confirmed) {
      deleteDocuments([docId]);
    }
  };

  return (
    <Box sx={{ display: 'flex', alignItems: 'center', gap: 1 }}>
      <Typography sx={{ flex: 1, minWidth: 0 }}>
        {name}
      </Typography>
      <Button size="small" onClick={doOpen}>
        Open
      </Button>
      {canDelete && (
        <ButtonTooltip title="Delete applet" aria-label="Delete applet" onClick={doDelete}>
          <Delete />
        </ButtonTooltip>
      )}
      {ConfirmDialog}
    </Box>
  );
};
