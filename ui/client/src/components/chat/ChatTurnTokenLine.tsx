import { ChatTurnTokens } from '../../stores/useChatStore';
import { ChatTokens } from './ChatTokens';

// One pair's token line; nothing until a token number came.
export const ChatTurnTokenLine = ({
  tokens,
}: {
  tokens: ChatTurnTokens,
}) => {
  return (
    <>
      {(tokens.promptEstimate !== null || tokens.liveCount > 0 || tokens.ollamaCounts) && (
        <ChatTokens
          promptEstimate={tokens.promptEstimate}
          piecesEstimate={tokens.piecesEstimate}
          projectEstimate={tokens.projectEstimate}
          historyEstimate={tokens.historyEstimate}
          liveCount={tokens.liveCount}
          ollamaCounts={tokens.ollamaCounts}
        />
      )}
    </>
  );
};
