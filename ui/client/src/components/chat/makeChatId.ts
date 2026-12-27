export const CHAT_ID_PREFIX = 'chat-';

const RANDOM_CHARS = 'ABCDEFGHIJKLMNOPQRSTUVWXYZ0123456789';
const RANDOM_LENGTH = 4;

const pad = (value: number, length: number): string => {
  return String(value).padStart(length, '0');
};

// A new chat id: "chat-" + local time with milliseconds, file-safe, + "-" + 4 random letters or digits.
export const makeChatId = (now: Date = new Date()): string => {
  const date = `${now.getFullYear()}-${pad(now.getMonth() + 1, 2)}-${pad(now.getDate(), 2)}`;
  const time = `${pad(now.getHours(), 2)}-${pad(now.getMinutes(), 2)}-${pad(now.getSeconds(), 2)}-${pad(now.getMilliseconds(), 3)}`;
  let random = '';
  for (let index = 0; index < RANDOM_LENGTH; index++) {
    random += RANDOM_CHARS[Math.floor(Math.random() * RANDOM_CHARS.length)];
  }
  return `${CHAT_ID_PREFIX}${date}T${time}-${random}`;
};
