import { ChatTurnTokens } from '../../objects/ChatTurn';
import { ChatTokens } from './ChatTokens';

// One turn's token line; nothing until a token number came.
export const ChatTurnTokenLine = ({
  tokens,
}: {
  tokens: ChatTurnTokens,
}) => {
  return (
    <>
      {(tokens.estimate.prompt !== null || tokens.estimate.answer > 0 || tokens.real) && (
        <ChatTokens
          estimate={tokens.estimate}
          real={tokens.real}
        />
      )}
    </>
  );
};
