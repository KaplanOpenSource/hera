import { Chat } from '@mui/icons-material';
import { ButtonTooltip } from '../../elements/ButtonTooltip';
import { AddDocumentButton, DocKind } from '../project/AddDocumentButton';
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
        <>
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
        </>
      }
    />
  );
};
