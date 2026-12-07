import { Add } from '@mui/icons-material';
import { List, ListItem, ListItemButton, ListItemText, Stack, Typography } from '@mui/material';
import { ButtonTooltip } from '../../elements/ButtonTooltip';
import { useChatStore } from '../../stores/useChatStore';
import { NEW_CHAT_TEXT } from '../chat/chatTexts';
import { makeChatId } from '../chat/makeChatId';
import { CHAT_TAB_NAME } from '../layout/tabs/ChatTab';

export const CHATS_TITLE = 'Chats';
export const NO_CHATS_TEXT = 'No chats.';

// "1 question" or "3 questions".
const questionCountText = (questionCount: number) => {
  if (questionCount === 1) {
    return '1 question';
  }
  return `${questionCount} questions`;
};

// The project's chats by first question, newest first; a click opens one in its tab.
export const SavedChatsList = ({
  onSelectItem,
}: {
  onSelectItem: (rawId: string | undefined) => void,
}) => {
  const chats = useChatStore((state) => state.chats);
  const addChat = useChatStore((state) => state.addChat);
  // A chat id starts with its time, so a reverse sort is newest first.
  const chatIds = Object.keys(chats).sort().reverse();

  const newChat = () => {
    const chatId = makeChatId();
    addChat(chatId);
    onSelectItem(chatId);
  };

  return (
    <>
      <Stack direction="row" alignItems="center" spacing={0.5} sx={{ mt: 2, mb: 1 }}>
        <Typography variant="overline" sx={{ color: 'text.secondary', fontWeight: 600, letterSpacing: 1 }}>
          {CHATS_TITLE}
        </Typography>
        <ButtonTooltip title={NEW_CHAT_TEXT} aria-label={NEW_CHAT_TEXT} onClick={newChat}>
          <Add />
        </ButtonTooltip>
      </Stack>
      {chatIds.length === 0 && (
        <Typography variant="body2" color="text.secondary" sx={{ px: 1 }}>{NO_CHATS_TEXT}</Typography>
      )}
      <List dense disablePadding aria-label={CHATS_TITLE}>
        {chatIds.map((chatId) => (
          <ListItem key={chatId} disablePadding>
            <ListItemButton onClick={() => onSelectItem(chatId)}>
              <ListItemText
                primary={chats[chatId].title || CHAT_TAB_NAME}
                secondary={questionCountText(chats[chatId].questionCount)}
                primaryTypographyProps={{ noWrap: true }}
              />
            </ListItemButton>
          </ListItem>
        ))}
      </List>
    </>
  );
};
