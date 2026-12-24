import { Chat } from '@mui/icons-material';
import { Box } from '@mui/material';
import { ButtonTooltip } from '../../elements/ButtonTooltip';
import { AddDocumentButton, DocKind } from '../project/AddDocumentButton';
import { ChooseProjectButton } from './ChooseProjectButton';
import { DocumentationButton } from './DocumentationButton';
import { HelpPage } from './HelpPage';

export const ProjectHelp = ({
  onNewChat,
  onDocumentCreated,
}: {
  onNewChat: () => void,
  onDocumentCreated: (docOid: string) => void,
}) => {
  return (
    <HelpPage
      text="Pick a document on the left to open it."
      buttons={
        <Box
          sx={{
            display: 'grid',
            gridTemplateColumns: '1fr 1fr',
            gap: 1.5,
            // All buttons get the widest one's width, with their icons in line.
            '& .MuiButton-root': { width: '100%', m: 0, px: 2, justifyContent: 'flex-start', whiteSpace: 'nowrap' },
          }}
        >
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
          <ChooseProjectButton />
          <DocumentationButton />
        </Box>
      }
    />
  );
};
