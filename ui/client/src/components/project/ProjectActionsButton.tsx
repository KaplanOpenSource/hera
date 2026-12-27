import { FolderOpen, MoreVert, Settings } from '@mui/icons-material';
import { Divider, Popover, Stack, Typography } from '@mui/material';
import { useState } from 'react';
import { ButtonTooltip } from '../../elements/ButtonTooltip';
import { PROJECT_FILES_ID } from '../../shared/idDocId';
import { AddDocumentButton } from './AddDocumentButton';
import { DeleteSelectedButton } from './DeleteSelectedButton';
import { DetectNotebooksButton } from './DetectNotebooksButton';

// "Actions" button in the explorer title: opens a popover holding the project actions.
export const ProjectActionsButton = ({
  selectedIds = [],
  filesDirectory,
  onSelectDocument,
  onOpenItem,
  onOpenConfig,
}: {
  selectedIds?: string[],
  filesDirectory?: string,
  // Sets the tree selection to a document (after creating one) or clears it (after deleting).
  onSelectDocument?: (docOid?: string) => void,
  onOpenItem: (rawId: string) => void,
  onOpenConfig: () => void,
}) => {
  const [anchorEl, setAnchorEl] = useState<HTMLElement | null>(null);

  return (
    <>
      <ButtonTooltip
        title="Actions"
        onClick={(e) => setAnchorEl(e.currentTarget)}
      >
        <MoreVert />
      </ButtonTooltip>
      <Popover
        open={Boolean(anchorEl)}
        anchorEl={anchorEl}
        onClose={() => setAnchorEl(null)}
        anchorOrigin={{ vertical: 'bottom', horizontal: 'left' }}
        onClick={(e) => e.stopPropagation()}
      >
        <Typography variant="h6" sx={{ px: 1.5, pt: 1, pb: 0.5, color: 'text.secondary' }}>
          Actions
        </Typography>
        <Divider />
        <Stack alignItems="flex-start" sx={{ px: 0.5, py: 0.5 }}>
          <ButtonTooltip
            button
            title="Project config"
            onClick={() => {
              onOpenConfig();
              setAnchorEl(null);
            }}
          >
            <Settings fontSize="small" />
          </ButtonTooltip>
          <ButtonTooltip
            button
            title="Browse project files"
            disabled={!filesDirectory}
            onClick={() => {
              onOpenItem(PROJECT_FILES_ID);
              setAnchorEl(null);
            }}
          >
            <FolderOpen fontSize="small" />
          </ButtonTooltip>
          <AddDocumentButton
            onDocumentCreated={(oid) => {
              onSelectDocument?.(oid);
              setAnchorEl(null);
            }}
          />
          <DetectNotebooksButton onDetected={() => setAnchorEl(null)} />
          <DeleteSelectedButton
            selectedIds={selectedIds}
            onDeleted={() => {
              onSelectDocument?.(undefined);
              setAnchorEl(null);
            }}
          />
        </Stack>
      </Popover>
    </>
  );
};
