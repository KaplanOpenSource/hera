import { Chat } from '@mui/icons-material';
import { Stack, Typography } from '@mui/material';
import { ButtonTooltip } from '../../elements/ButtonTooltip';
import { AddDocumentButton, DocKind } from '../project/AddDocumentButton';
import { DocumentationButton } from './DocumentationButton';

export const ProjectHelp = ({
  onNewChat,
  onDocumentCreated,
}: {
  onNewChat: () => void,
  onDocumentCreated: (docOid: string) => void,
}) => {
  return (
    <Stack alignItems="center" justifyContent="safe center" spacing={2} sx={{ p: 2, width: '100%', height: '100%', boxSizing: 'border-box', overflow: 'auto' }}>
      <Typography variant="h5">Welcome to Hera</Typography>
      <Typography>Pick a document on the left to open it.</Typography>
      <Stack direction="row" alignItems="center">
        <AddDocumentButton
          initialKind={DocKind.Notebook}
          title="New notebook"
          onDocumentCreated={onDocumentCreated}
        />
        <ButtonTooltip
          button
          title="New chat"
          onClick={onNewChat}
        >
          <Chat />
        </ButtonTooltip>
        <DocumentationButton />
      </Stack>
    </Stack>
  );
};
