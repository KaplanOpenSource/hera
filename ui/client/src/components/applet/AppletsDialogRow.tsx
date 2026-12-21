import { Delete, OpenInNew } from '@mui/icons-material';
import { Box, Typography } from '@mui/material';
import { ButtonTooltip } from '../../elements/ButtonTooltip';
import { useConfirm } from '../../elements/useConfirm';
import { deleteDocuments } from '../../io/deleteDocuments';
import { appletPath } from '../../shared/projectPath';
import { TabKind } from '../../shared/tabKind';
import { useShowDocument } from '../../shared/useShowDocument';
import { DocumentKindIcon } from '../project/DocumentKindIcon';

// One applet in the applets dialog: its name, an open icon and, for an applet document, a delete icon.
export const AppletsDialogRow = ({
  projectName,
  docId,
  appletKey,
  name,
  canDelete,
  saveFirst,
  save,
  onShown,
}: {
  projectName: string,
  // The workflow id for the default applet, else the applet document id.
  docId: string,
  // The last part of the applet address: the applet name, or the workflow id for the default applet.
  appletKey: string,
  name: string,
  canDelete: boolean,
  // True when the workflow must be saved before the applet opens.
  saveFirst: boolean,
  save?: () => Promise<void>,
  // Called after the applet document is shown.
  onShown: () => void,
}) => {
  const { confirmOpen, ConfirmDialog } = useConfirm();
  const showDocumentTab = useShowDocument();

  const doOpen = async () => {
    const address = appletPath(projectName, appletKey);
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

  const showDocument = () => {
    showDocumentTab(docId);
    onShown();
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
      <ButtonTooltip title="Open the applet in a new tab" aria-label="Open the applet in a new tab" onClick={doOpen}>
        <OpenInNew />
      </ButtonTooltip>
      {canDelete && (
        <ButtonTooltip title="Show the applet document" aria-label="Show the applet document" onClick={showDocument}>
          <DocumentKindIcon kind={TabKind.Applet} />
        </ButtonTooltip>
      )}
      {canDelete && (
        <ButtonTooltip title="Delete applet" aria-label="Delete applet" onClick={doDelete}>
          <Delete />
        </ButtonTooltip>
      )}
      {ConfirmDialog}
    </Box>
  );
};
